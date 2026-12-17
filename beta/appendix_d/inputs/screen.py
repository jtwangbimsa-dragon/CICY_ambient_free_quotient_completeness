from pretest import *
import numpy as np
def basis(M):
    # Column elementary operations with determinant +/-1.
    # Each equation cuts the current kernel down by one primitive condition or zero.
    r=len(M); L=[[int(i==j) for j in range(r)] for i in range(r)]
    for i,a in enumerate(M):
        vals=[sum(int(w)*v[j] for j,w in enumerate(a) if w)-v[i] for v in L]
        nz=[j for j,u in enumerate(vals) if u]
        if not nz:continue
        first=nz[0]
        for j in nz[1:]:
            while vals[j]:
                q=vals[first]//vals[j]
                L[first],L[j]=L[j],[v-q*w for v,w in zip(L[first],L[j])]
                vals[first],vals[j]=vals[j],vals[first]-q*vals[j]
        L.pop(first)
    return L
def makeform(x):
    d,q,T,c,e=setup(x);I=range(len(d))
    return np.array([T[t] for t in itertools.product(I,repeat=3)],dtype='int64').reshape([len(d)]*3),np.array(c,dtype='int64'),e
def divs(T,C,e,M):
    B=basis(M)
    assert B
    bound=max(sum(map(abs,v)) for v in B)
    assert max(int(C.max()),int(T.max()),int(-e))*max(1,bound)**3*64<2**62
    L=np.array(B,dtype='int64')
    assert np.array_equal(M@L.T,L.T)
    d=(L@np.einsum('abc,ia->ibc',T,L))@L.T
    c=L@C
    h=2*np.einsum('iii->i',d)+c
    assert not (h%12).any()
    pair=np.einsum('iij->ij',d)+np.einsum('ijj->ij',d)
    assert not (pair%2).any()
    gc=[math.gcd(*map(int,t.flat)) for t in (c,d,h//12,pair//2)]
    return math.gcd(*gc,e//2),gc,B
def permitted(T,c,e,M,o):
    g,gc,b=divs(T,c,e,M)
    assert g>0
    if g%o:return g,0,b
    # For a lift of order m, the action of g^s has order m/gcd(s,m)
    # and fixes the lattice of M^s. Test every subgroup of each possible lift.
    possible=[]
    for m in range(o,g+1,o):
        if g%m:continue
        if all(divs(T,c,e,np.linalg.matrix_power(M,int(s)),)[0]%(m//s)==0 for s in range(2,m) if m%s==0):
            possible.append(m)
    return g,possible,b
def mat(g,P):
    return np.array([g['pool'][P[k]] for k in g['base']],dtype='int64').T
def pass_orders(x,g):
    T,c,e=makeform(x); I=range(len(T));ct=0
    good=collections.Counter();post=collections.Counter()
    for s in automorphisms(*setup(x)[2:4]):
        ct+=1
        m=math.lcm(*map(len,orbits(s)))
        M=np.eye(len(T),dtype='int64')[list(s)].T
        gcd,opts,B=permitted(T,c,e,M,m)
        if gcd%m==0: good[m]+=1
        if opts:post[m]+=1
    return ct,good,post
def main():
    full=collections.defaultdict(list)
    for n,count,o,P in rows('logs/gap.out'):
        full[n].append((count,o,P))
    assert len(full)==311
    old={x['Num']:x for x in rows('input/regression.jsonl')}
    with open('results/screens.jsonl','w') as w, open('results/lattice.jsonl','w') as a:
        for x in rows('input/open.jsonl'):
            n=x['Num'];g=json.load(open(f'results/groups/{n}.json'))
            T,c,e=makeform(x); total=collections.Counter(); ss=collections.Counter(); high=collections.Counter();after=collections.Counter()
            poss=set(); through=set(); cn=0; aid=0
            for i,(size,o,P) in enumerate(full[n]):
                M=mat(g,P)
                assert math.lcm(*map(len,orbits(P)))==o
                assert np.array_equal(M.T@c,c)
                assert np.array_equal((M.T@np.einsum('ijk,ia->ajk',T,M))@M,T)
                gcd,opts,B=permitted(T,c,e,M,o)
                if o==1:aid=gcd
                total[o]+=size
                if gcd%o==0:
                    ss[o]+=size;poss.add(o)
                if opts:
                    after[o]+=size;through.update(opts);cn+=1
                print(json.dumps([n,i,size,o,gcd,opts or [],P],separators=(',',':')),file=w)
            assert sum(total.values())==g['order']
            ct,perms,post=pass_orders(x,g)
            assert perms<=ss and post<=after and aid==1
            non=ss-perms
            if n in old:
                assert g['order']==old[n]['candidate_matrix_count']
                assert dict(non)=={int(k):v for k,v in old[n]['hist'].items()},(n,non,x['hist'])
            rec=dict(Num=n,Euler=e,rank=len(T),group=g['order'],nclasses=len(full[n]),perms=ct,perms_pass=dict(perms),nonperm=dict(non),perms_post=dict(post),nonperm_post=dict(after-post),passed_all_powers=dict(after),class_pass_count=cn,kernel_bound=aid,orders=sorted(through))
            print(json.dumps(rec,separators=(',',':')),file=a,flush=True)
            if n not in old: print(n,str(rec),flush=True)
    print('matched',len(old))
if __name__=='__main__':main()
