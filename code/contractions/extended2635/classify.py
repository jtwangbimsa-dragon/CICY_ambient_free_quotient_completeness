"""Cross the two searches. Identify the observed local patterns only after search."""
from pathlib import Path
import json, csv
from collections import Counter,defaultdict
from itertools import combinations_with_replacement as multisets,permutations
from functools import lru_cache
from math import prod
O=Path(__file__).resolve().parent/'results'
# Direct transcription of rows in D.2 and D.3; vertical bar separates merged parts from Q.
# Each tuple is (ambient dimension, degrees in incidence columns, degrees in unchanged columns).
templates={
'i': ['1:11:', '1:10:', '1:01:'],
'ii':['1:101:', '1:010:', '1:001:'],
'iii':['1:1100:', '1:0010:', '1:0001:'],
'iv':['2:11:', '1:01:'],
'v':['2:110:', '1:001:'],
'vi':['1:100:', '1:010:', '1:001:'],
'vii':['2:10:1', '1:01:1', '1:01:0'],
'viii':['2:100:1', '1:010:1', '1:001:0'],
'ix':['3:11:'],
'x':['2:10:1','2:01:1'],
'xi':['2:10:10','2:01:01','1:00:11'],
'ex1':['1:200:','1:010:','1:001:'],
'ex2':['2:100:2','1:010:0','1:001:0'],
'ex3':['2:100:11','1:010:00','1:001:00','1:000:11']}
def pattern(t):
    pp=[r.split(':') for r in templates[t]]
    return tuple(int(a) for a,b,c in pp),tuple(zip(*(tuple(map(int,b)) for a,b,c in pp))),tuple(zip(*(tuple(map(int,c)) for a,b,c in pp)))
def form(d,P,Q):return tuple(d),tuple(sorted(P)),tuple(sorted(Q))
lookup={}
for t in templates:
    d,u,q=pattern(t)
    for p in permutations(range(len(d))):
        def perm(c):return tuple(c[i] for i in p)
        sig=form(perm(d),[perm(c) for c in u],[perm(c) for c in q])
        assert lookup.setdefault(sig,t)==t
def parse():
    states={};keys={};E={};C={};N={}
    with (O/'numbers.tsv').open() as f:
        for l in f:
            a,key,eta,c2,t=l.rstrip().split('\t');a=int(a)
            assert key not in keys
            keys[key]=a;states[a]=key;E[a]=int(eta)
            C[a]=tuple(map(int,t.split()));N[a]=tuple(map(int,c2.split()))
    return states,keys,E,C,N
@lru_cache(None)
def tri_idx(m):
    return {a:i for i,a in enumerate(multisets(range(m),3))}
def product_left(d,columns):
    p={tuple(d):1}
    for c in sorted(columns,key=lambda x:sum(bool(i) for i in x)):
        nxt=defaultdict(int)
        for j,x in enumerate(c):
            if x:
                for a,v in p.items():
                    if a[j]:
                        goal=a[:j]+(a[j]-1,)+a[j+1:]
                        nxt[goal]+=x*v
        p=nxt
    return p
def unit(m,j):return tuple(int(i==j) for i in range(m))
@lru_cache(6000)
def possible(d,cols):
    # Test all row sets on the *target* matrix simultaneously. Includes merged column.
    m=len(d); bound=1<<m
    f=[0]*bound
    for h in cols:f[h]-=1
    for j,v in enumerate(d):f[1<<j]+=v
    for j in range(m):
        a=1<<j
        for begin in range(a,bound,a*2):
            for i in range(begin,begin+a):f[i]+=f[i-a]
    return tuple((i,h) for i,h in enumerate(f) if i and h<=2)
def support(c):return sum(1<<i for i,x in enumerate(c) if x)
def coords(mask):return [i for i in range(mask.bit_length()) if (mask>>i)&1]
def edge(src,r,dst,T):
    cols=[tuple(map(int,c)) for c in src.split('.')]
    u=[];q=[]
    for c in cols:
        (u if c[r] else q).append(c[:r]+c[r+1:])
    merged=tuple(map(sum,zip(*u)));m=len(merged)
    new=q+[merged];d=tuple(sum(row)-1 for row in zip(*new))
    assert '.'.join(sorted(''.join(map(str,c)) for c in new))==dst
    idx=tri_idx(m);non=coords(support(merged))
    inter=[sum(merged[i]*merged[j]*T[idx[tuple(sorted((i,j,k)))]] for i in non for j in non) for k in range(m)]
    assert min(inter)==0 and max(inter)>0 and sum(a*b for a,b in zip(merged,inter))==0
    Z=sum(1<<i for i,x in enumerate(inter) if not x)
    sup=support(merged)
    all_qual=[(i,h) for i,h in possible(d,tuple(sorted(map(support,new)))) if i&sup==sup]
    assert all_qual and all(h==2 for i,h in all_qual)
    minimal=(1<<m)-1
    for A,h in all_qual:minimal &= A
    assert (minimal,2) in all_qual
    assert (Z,2) in all_qual and minimal&Z==minimal
    I=coords(minimal);R=coords(((1<<m)-1)^minimal)
    def sub(c):return tuple(c[i] for i in I)
    def ext(c):return tuple(c[i] for i in R)
    internal=[sub(c) for c in q if not any(ext(c))]
    outside=[c for c in q if any(ext(c))]
    bvec=tuple(sum(c[i] for c in outside) for i in I)
    typ=lookup.get(form(sub(d),[sub(c) for c in u],internal),'unknown')
    def square(v):
        return product_left(sub(d),internal+[sub(merged),v,v]).get((0,)*len(I),0)
    degree=square(bvec);cc=square(sub(merged))
    prod_ext=product_left(ext(d),[ext(c) for c in outside])
    weights=[prod_ext.get(unit(len(R),j),0) for j in range(len(R))]
    assert degree>0 and cc>0 and sum(weights)>0
    assert [cc*w for w in weights]==[inter[j] for j in R]
    translate=lambda L:[i+1+(i>=r) for i in L]
    return [typ,translate(I),len(all_qual),len(non),list(bvec),degree,weights,translate(coords(Z)),cc,inter]
def main():
    states,keys,E,C,N=parse()
    arc=defaultdict(dict); roots={};tags={}
    for line in open(O/'arrows.tsv'):
        a,r,b,eta,cube=map(int,line.split())
        assert r not in arc[a] and (b>=0)==(cube==0)==(eta==E[a])
        assert E[a]>=eta and (E[a]-eta)%2==0
        arc[a][r]=(b,eta,cube)
    for line in open(O/'index.tsv'):
        n,t,a=line.split();roots[int(n),t]=int(a)
    meta={r['num']:r for r in map(json.loads,open(O/'catalogue.jsonl'))}
    for (n,t),v in roots.items():
        assert E[v]==meta[n]['chi'] and N[v]==tuple(meta[n]['c2']),(n,t,E[v],N[v],meta[n]['chi'],meta[n]['c2'])
    checks=Counter()
    for line in open(O/'cubic_states.tsv'):
        n,mode,ds,key,val,tri=line.strip().split('\t')
        a=keys[key];n=int(n);z=list(map(int,val.split(',')))
        assert tuple(map(int,tri.split(',')))==C[a]
        assert {i:v for i,v in enumerate(z) if v>=0}=={i:q[2] for i,q in arc[a].items()}
        orig=meta[n]
        deleted={int(i)-1 for i in ds.split(',') if i}
        assert tuple(x for i,x in enumerate(orig['c2']) if i not in deleted)==N[a] and orig['chi']==E[a]
        assert tags.setdefault(a,mode)==mode
        checks['cubic_family_comparisons']+=1
        checks['cubic_entries_checked']+=len(C[a])
        checks['c2_entries_checked']+=len(N[a])
        checks['candidate_cubes_checked']+=len(arc[a])
    assert set(tags)==set(states)
    counts={v:Counter() for v in 'CF'};fstats={v:Counter() for v in 'CF'}
    with (O/'blocks.jsonl').open('w') as f:
        for a in range(len(states)):
            t=tags[a];cnt=counts[t];cnt['nodes']+=1
            cnt['ineligible']+=len(N[a])-len(arc[a])
            for r,(b,eta,cube) in arc[a].items():
                cnt['candidates']+=1
                if b<0:cnt['rejected']+=1;continue
                cnt['accepted']+=1
                rec=edge(states[a],r,states[b],C[b])
                s,I,k,num,B,K2,V,Z,q2,vec=rec
                fstats[t][s]+=1
                cnt['B0_'+str(sum(B))]+=1;cnt['K2_'+str(K2)]+=1
                cnt['Z_larger']+=Z!=I;cnt['I_larger_support']+=len(I)>num
                cnt['outside_min']=min(cnt.get('outside_min',999),sum(V));cnt['outside_max']=max(cnt['outside_max'],sum(V))
                cnt['P'+str(states[a].count('.')-states[b].count('.'))]+=1
                f.write(json.dumps([a,r+1,b]+rec,separators=(',',':'))+'\n')
    res=dict(finite=checks,counts=counts,types=fstats)
    print(json.dumps(res,indent=1))
    (O/'closure.json').write_text(json.dumps(res,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
