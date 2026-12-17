"""Evidence for the existence question in the 311 chosen CICY presentations.
Run with Python 3, NumPy and SymPy. This uses the adjacent research inputs.
The paper and the source tables are never overwritten. No random search.
"""
from pathlib import Path
import csv, itertools as it, json, math, os, sys, hashlib
from collections import Counter, defaultdict
if not __debug__:
    raise RuntimeError("Enable Python assertions")
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[k]='1'
os.environ.pop('DATA311', None)
sys.dont_write_bytecode=True
W=Path(__file__).resolve().parent
small=W/'inputs'
checks=W.parent/'checks'
sys.path.insert(0,str(small))
from enumerate_moves import canonical,pack
from chow import invariants, coefficient
import numpy as np
from prime import vertical_number,vertical,candidates,build,make,makeform,permutations,prime_order,divs,setup
from check_E3 import audit_configuration
from screen import permitted
from permutations_test import orbits

def read(fn):
    with open(fn,encoding='utf-8-sig') as f: return list(csv.reader(f))[1:]
def jsons(path):
    with open(path) as f: yield from map(json.loads,f)
def save(file,header,values):
    with (W/file).open('w',encoding='utf-8-sig',newline='') as f:
        out=csv.writer(f);out.writerow(header); out.writerows(values)
def cfg(mat):
    return tuple(sum(row)-1 for row in mat),tuple(zip(*mat))
def key(mat):
    return canonical(pack(*cfg(mat)))
def drop(v,i):
    return v[:i]+v[i+1:]
def cut(v,I):
    return tuple(v[i] for i in I)
def signature(d,U,Q):
    return (tuple(d),tuple(sorted(U)),tuple(sorted(Q)))
def vector(t):
    return tuple(map(int,t))
# Rows are ordered as in the small internal blocks of the determinant proof.
# Each template gives (internal dimensions, parts of c, remaining internal columns).
patterns={
    'ii': ('111',['100','010','101'],[]),
    'vi': ('111',['100','010','001'],[]),
    'viii': ('211',['100','010','001'],['110']),
    'x': ('22',['10','01'],['11']),
    'xi': ('221',['100','010'],['101','011']),
}
lookup={}
for t,(dims,p,q) in patterns.items():
    for perm in it.permutations(range(len(dims))):
        sig=signature(cut(vector(dims),perm),[cut(vector(z),perm) for z in p],[cut(vector(z),perm) for z in q])
        assert lookup.setdefault(sig,t)==t

# Recover the 311 entries by taking the complement of the two chosen
# classes and recover their 172-entry subset from the fixed-point results.
prior={int(z[0]):z for z in read(small/'summary.csv')}
assert (small/'summary.csv').read_bytes()==(checks/'extra/second/summary.csv').read_bytes()
beta={int(j[0]):label for file,label in [('01_direct_class_4874.csv','Direct'),
    ('02_extended_class_2635.csv','Extended')] for j in read(checks/file)}
originals={n:(o,seq,rperm,cperm) for n,o,seq,rperm,cperm in jsons(small/'paths.jsonl')}
ids=set(originals)
assert ids.isdisjoint(beta) and len(ids)==311
beta.update({n:'Additional' if n in prior else 'Other' for n in ids})
assert Counter(beta.values())=={'Direct':4874,'Extended':2635,'Additional':172,'Other':139}
atlas={v['Num']:v for v in jsons(small/'atlas.jsonl') if v['Num'] in ids}
X={x['Num']:x for x in jsons(small/'open.jsonl')}
ox={(n,j):(originals[n][0],h,tuple(g),None,None,None,t) for n,j,h,g,t in jsons(small/'examples.jsonl')}
assert ids==set(atlas)==set(X)==set(originals)
for n in ids:
    assert X[n]['rows']==atlas[n]['working_conf']
    assert list(cfg(X[n]['rows'])[0])==X[n]['dim']
assert set(prior)=={n for n in ids if beta[n]=='Additional'}
assert all(int(v[-1])==0 for v in prior.values())
assert sum(int(v[2]) for v in prior.values())==4082
for v in jsons(small/'matrices172.jsonl'):
    assert v['rows']==X[v['Num']]['rows']
matrices=defaultdict(list)
for n in sorted(ids):
    matrices[key(X[n]['rows'])].append(n)
assert len(matrices)==226 and all(len({beta[n] for n in ns})==1 for ns in matrices.values())

# Recheck actual matrix operations, without any deformation or identity graph.
# For a successful block we record the intersection number of the external
# product against the sum of its hyperplanes and verify zero degeneracy.
def step(M,i):
    dims,Q=cfg(M)
    assert max(M[i])==1 and min(M[i])>=0
    U,H=([drop(col,i) for col in Q if col[i]==w] for w in (1,0))
    D=drop(dims,i)
    assert len(U)==dims[i]+1 and all(any(v) for v in U)
    c=tuple(map(sum,zip(*U)))
    core=tuple(j for j,k in enumerate(c) if k)
    for I in it.chain([core],(core+(j,) for j,v in enumerate(c) if v==0)):
        outside=[j for j in range(len(D)) if j not in I]
        internal=[cut(v,I) for v in H if not any(cut(v,outside))]
        typ=lookup.get(signature(cut(D,I),[cut(v,I) for v in U],internal))
        if not typ: continue
        E=cut(D,outside)
        Qext=[cut(v,outside) for v in H if any(cut(v,outside))]
        assert len(Qext)==sum(E)-1 and len(internal)+1==sum(cut(D,I))-2
        z=sum(coefficient(E,Qext).values())
        if z<=0: continue
        # The degeneracy polynomial has positive support precisely on the
        # quartics using each part at most twice.
        assert len(H)==sum(D)-4
        for indices in it.combinations_with_replacement(range(len(U)),4):
            if max(Counter(indices).values())<=2:
                assert not sum(coefficient(D,H+[U[r]for r in indices]).values())
        N=[list(row) for row in zip(c,*H)]
        assert invariants(*cfg(N))[2]==invariants(*cfg(M))[2]
        return N,(typ,i+1,tuple(j+1+(j>=i) for j in I),z)
    raise AssertionError((M,i))

def lift(n,prime):
    o,seq,ar,ac=originals[n]
    src=atlas[n]['original_selected_conf']
    assert key(src)==key(X[n]['rows'])
    matches=sorted(j for (k,j),v in ox.items() if k==n and v[2]==(prime,1) and v[0]==o)
    assert matches
    j=matches[0]
    assert ox[n,j][1][0]==len(X[n]['dim'])
    assert len(o)==len(ar) and sorted(ar)==list(range(len(o)))
    assert sorted(ac)==list(range(len(o[0])))
    chain=[]
    for i in seq:
        src,info=step(src,i)
        chain.append(info)
    assert src==[[o[i][k] for k in ac] for i in ar]
    return j,chain

def check5636():
    # Two identical dP5 blocks with the last column restricting to -K on both.
    r=[[1,0,1,0,1,0],[0,1,0,1,0,1],[1,1,0,0,0,0],[0,0,1,1,0,0],[0,0,0,0,1,1]]
    rows=[z[:-1]+[0]*5+[z[-1]] for z in r]+[[0]*5+z for z in r]
    assert key(rows)==key(X[5636]['rows'])

def obstruction(n,p):
    # Every ambient automorphism preserves each dimension group and each
    # subset defined by the multiset of pair indices within such a group.
    d,q=cfg(X[n]['rows']);T,C,e=invariants(d,q)
    def chi(I):
        h=sum(C[j] for j in I)+2*sum(T[k] for k in it.product(I,repeat=3))
        assert h%12==0
        return h//12
    groups=[]
    for dim in sorted(set(d)):
        I=[i for i,t in enumerate(d) if t==dim]
        groups.append((dim,'all',I))
    for dim,_,I in list(groups):
        part=defaultdict(list)
        for i in I:
            part[tuple(sorted(chi([i,j]) for j in I if i!=j))].append(i)
        for v,J in part.items():
            groups.append((dim,str(v),J))
    for dim,label,I in groups:
        a=chi(I)
        if a%p:
            return [dim,label,' '.join(str(j+1)for j in I),a]
    return ['','','','']

def koszul(d,Q,u):
    """Upper bound for h^0 of the ambient ideal in degree u, via Koszul."""
    b=0
    for j in range(1,len(Q)+1):
        for group in it.combinations(Q,j):
            w=[v-sum(q[i] for q in group) for i,v in enumerate(u)]
            if any(-k<=v<0 for k,v in zip(d,w)):continue
            if sum(k for k,v in zip(d,w) if v<0)==j-1:
                b+=math.prod(math.comb(k+v if v>=0 else -v-1,k) for k,v in zip(d,w))
    return b

def check_small():
    index=[]; traces=[]
    # Row positions in the working matrices, starting at one.
    positions={3918:(5,7,8,9,6),3966:(5,9,7,8,6),5252:(2,7,4,5,6)}
    for n in (3918,3966,5252,6502):
        x=X[n]
        assert audit_configuration(dict(Num=n,working_conf=x['rows'],working_ambient_dimensions=x['dim'],
                                         canonical_hash_working=x['canonical_hash']))['E3_certified']
        d,Q,T,C,e=setup(x)
        H=[vertical_number(d,Q,i) for i in range(len(d))]
        assert all(h==vertical(d,Q,T,i) and h>=0 for i,h in enumerate(H))
        ix,left=candidates(x,H,[])
        assert not left
        G=build(x,make(x));assert G
        T,C,e=makeform(x)
        rank=len(d)
        ident=np.eye(rank,dtype='int64')
        assert divs(T,C,e,ident)[0]==1
        kept=[]; seen=set(); counts=Counter()
        for s in permutations(G):
            A=np.array([G['pool'][s[k]] for k in G['base']],dtype='int64').T
            assert tuple(A.flat) not in seen
            seen.add(tuple(A.flat))
            assert np.array_equal(A.T@C,C)
            assert np.array_equal((A.T@np.einsum('ijk,ia->ajk',T,A))@A,T)
            o=math.lcm(*map(len,orbits(s)))
            if n==6502:
                if o==1 or not permitted(T,C,e,A,o)[1]: continue
                assert o==3 and {s[i] for i in G['base']}==set(G['base'])
            else:
                p=prime_order(s)
                if p<=1:continue
                assert p==o
                counts[p]+=1
                if divs(T,C,e,A)[0]%p:continue
                assert o==2
                a,b,x1,y1,c1=[i-1 for i in positions[n]]
                ext=[x1,y1,c1]; base=[i for i in range(rank) if i not in ext]
                assert (d[x1],d[y1],d[c1])==(2,2,1)
                assert np.array_equal(A[:,[a,b,x1,y1,c1]],ident[:,[b,a,y1,x1,c1]])
                assert not np.any(A[np.ix_(ext,base)])
                assert np.array_equal(A@A,ident)
            kept.append(A)
        assert len(seen)==G['order']
        if n!=6502:
            def wd(*rows):return tuple(int(k in rows)for k in range(rank))
            tail=[wd(a,x1),wd(b,y1),wd(c1,x1,y1),wd(c1,x1,y1)]
            assert Counter(v for v in Q if any(cut(v,ext)))==Counter(tail)
            assert sum(cut(d,base))-(len(Q)-4)==2
            assert [koszul(d,Q,v) for v in tail]==[1,1,2,2]
            assert len(kept)==(4 if n==5252 else 32)
        else:
            assert len(kept)==2 and np.array_equal(kept[0]@kept[1],ident)
        index.append([n,ix,len(G['pool']),len(seen),sum(counts.values()) if n!=6502 else '',
                      len(kept), ' '.join(map(str,positions.get(n,[]))), ' '.join(map(str,H))])
        traces.append({'entry':n,'rows':x['rows'],'pool':G['pool'],'matrix_columns_are_images':[A.tolist() for A in kept]})
    save('lattice_checks.csv',['entry','initial_Smith_product','pool','lattice_group','prime_elements',
                               'survivors','a b x y t','line_counts'],index)
    (W/'lattice_checks.json').write_text(json.dumps(traces,separators=(',',':'))+'\n')
    print('Small lattice checks',index)

from permutations_test import automorphisms,orbits,divisor
from sympy import Matrix
def compose(a,b):return tuple(a[j]for j in b)
def permutation_test(k):
    d,q=k;T,c,e=invariants(d,q)
    rr=range(len(d))
    assert Matrix([[sum(T[i,j,h]for h in rr)for j in rr]for i in rr]).det()!=0
    assert math.gcd(*divisor(T,c,e,orbits(tuple(rr))))==1
    F=set(); possible=defaultdict(set)
    for h in automorphisms(T,c):
        if any(d[i]!=d[j] for i,j in enumerate(h)):continue
        cy=orbits(h); order=math.lcm(*map(len,cy))
        if order==1:continue
        if math.gcd(*divisor(T,c,e,cy))%order==0:
            F.add(h)
            possible['C'+str(order)].add(len(cy))
    inv=[a for a in F if compose(a,a)==tuple(rr)]
    for a,b in it.combinations(inv,2):
        ab=compose(a,b)
        if compose(b,a)!=ab or ab not in F:continue
        possible['V4'].add(len({min(i,a[i],b[i],ab[i])for i in rr}))
    return possible

def main():
    check_small()
    check5636()
    tally=Counter(); steps=[]; table=[]; detail=[]; used=[]
    group={(2,1):'C2',(3,1):'C3',(4,1):'C4',(6,2):'C6',(12,2):'C12',(4,2):'V4'}
    for k,ns in matrices.items():
        rep=ns[0]
        if rep in prior or rep in (3918,5252):
            for n in ns:
                test='Beta D' if n in prior else 'Fixed fibre'
                table.append([n,rep,'No',test,'','','','','','','','',''])
                tally['No']+=1
            continue
        if rep==5636:
            assert ns==[5636]
            table.append([5636,5636,'Yes','dP5 x dP5','C5',2,'','', 'Index',*obstruction(5636,5)])
            tally['Yes']+=1;tally['Index']+=1
            continue
        p=3 if rep in (6502,7810) else 2
        # Require a catalogue example on exactly the ending matrix, without
        # using any different graph configuration, deformation, or graph path.
        choices=[n for n in ns if key(atlas[n]['original_selected_conf'])==k and
                 any(z==n and v[2]==(p,1) for (z,j),v in ox.items())]
        w=min(choices,key=lambda n:(len(originals[n][1]),n))
        _,chain=lift(w,p)
        used.append(w)
        for i,(typ,row,I,z) in enumerate(chain,1):
            steps.append([w,i,typ,row,' '.join(map(str,I)),z])
        valid=permutation_test(k)
        records=[]
        for (v,j),raw in ox.items():
            if v!=w or raw[2] not in group:continue
            assert raw[0]==originals[w][0] and raw[1][0]==len(k[0])
            g,h=group[raw[2]],raw[6][0]
            if g in ('C2','C3') and obstruction(w,raw[2][0])[-1]:
                flag='Index'
            elif h not in valid[g]:
                flag='Group' if not valid[g] else 'Picard rank'
            else: flag='Undecided'
            records.append((flag,g,j,h))
        assert records
        flag,g,j,h=min(records,key=lambda v:(['Index','Group','Picard rank','Undecided'].index(v[0]),v[1],v[2]))
        for n in ns:
            assert key(X[n]['rows'])==key(X[w]['rows'])
            observed=obstruction(n,int(g[1:])) if flag=='Index' else ['','','','']
            if flag=='Index':assert observed[-1] and h not in valid[g]
            outcome='Ambient (all)' if n==6502 else flag
            table.append([n,rep,'Yes','Oxford',g,h,w,j,outcome,*observed])
            tally[outcome]+=1;tally['Yes']+=1
        detail.append([rep,' '.join(map(str,ns)),w,j,g,h,' '.join(map(str,sorted(valid[g]))) or 'none',
                       flag,' '.join(v[0] for v in chain)])
    assert (len(table),len(set(row[0]for row in table)))==(311,311)
    assert len(set(used))==78 and len(steps)==245
    assert Counter(x[2] for x in steps)==dict(ii=38,vi=63,viii=38,x=34,xi=72)
    assert tally['No']==175 and tally['Yes']==136
    assert all(z[2]=='Yes' for z in table if z[8])
    save('chosen_311.csv',['CICY 编号','指定矩阵代表','有无非平凡自由作用','依据','实例群','商 h11',
                           'Oxford 编号','目录序号','环境诱导检验','环境维数','分组依据','求和行号','固定类的欧拉示性数'],sorted(table))
    save('steps.csv',['source','step','type','deleted_row','internal_rows_before_deletion','external_intersection'],sorted(steps))
    save('permutations.csv',['representative','entries','Oxford','record','group','quotient_h11','ambient_h11_upper_set',
                             'obstruction','chain_to_Oxford'],sorted(detail))
    by={z[0]:z for z in table}
    data=[]
    labels={'Ambient (all)':'全部由环境诱导','Undecided':'尚待判定','Group':'有非环境实例','Picard rank':'有非环境实例','Index':'有非环境实例'}
    direct={int(z[0]) for z in read(checks/'extra/direct/fixed_direct.csv') if z[3]=='unresolved'}
    extended={int(z[0]) for z in read(checks/'extended_prime.csv')}
    assert len(direct)==74 and len(extended)==10
    for n in sorted(beta):
        if n in by:
            v=by[n]
            positive=v[2]=='Yes'
            ambient=labels[v[8]] if positive else '无非平凡自由作用'
            src={'Oxford':'目录实例与行列式重构','dP5 x dP5':'五次 del Pezzo 曲面乘积','Fixed fibre':'纤维上的固定点','Beta D':'长版附录 D'}[v[3]]
        else:
            assert beta[n] in ('Direct','Extended')
            positive=n in direct or n in extended
            ambient='全部由环境诱导' if positive else '无非平凡自由作用'
            src=beta[n]
        data.append([n,'有' if positive else '无',ambient,src])
    assert len(data)==len(set(z[0]for z in data))==7820
    assert Counter(z[2]for z in data)=={'全部由环境诱导':85,'尚待判定':68,'有非环境实例':67,'无非平凡自由作用':7600}
    save('chosen_7820.csv',['CICY 编号','指定表示是否有光滑成员带非平凡有限自由作用','非平凡自由作用的环境诱导性','存在性判断依据'],data)
    print('Source matrix paths:',len(used),'steps:',len(steps),Counter(x[2]for x in steps))
    print(tally)
    print('All chosen entries by existence:',Counter(z[1] for z in data))
    print('Nonambient examples:',sum(tally[v] for v in ('Index','Group','Picard rank')))
if __name__=='__main__':main()
