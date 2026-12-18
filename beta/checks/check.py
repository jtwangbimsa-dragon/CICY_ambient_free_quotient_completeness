"""Numerical checks for Sections 5.1.3 and 5.2 of the beta draft. Python 3.10+."""
from pathlib import Path
from itertools import combinations, product, permutations
from collections import defaultdict, Counter
from math import gcd
import json, csv
from chow import invariants, coefficient

p = Path(__file__).resolve().parent
def load(k):
    with next((p.parents[1]/"data/chosen_configurations").glob(f"{k:02}_*.csv")).open(encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            yield int(r['Num']), (tuple(json.loads(r['Ambient dimensions'])),
                tuple(zip(*json.loads(r['Chosen configuration matrix']))))

def direct():
    simple = {}
    for num,(d,c) in load(1):
        rows = [v for n,v in zip(d,zip(*c)) if n==1]
        if len(set(rows))==len(rows): simple[num]=(d,c)
    assert len(simple)==4613 and simple==dict(load(6))
    print('Direct:',len(dict(load(1))),'without repeated P1 rows:',len(simple))

def extended():
    counts = Counter()
    out={}
    with (p/'indices.csv').open('w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['Number','Single gcd','Combined gcd','Blocks (1-based), indices','Pair indices','Fixed rows','3-cycles','Quotient h11','Quotient h21'])
        for num,(d,c) in load(2):
            T,C,e=invariants(d,c)
            def chi(S):
                v=2*sum(T[a] for a in product(S,repeat=3))+sum(C[i] for i in S)
                assert v%12==0
                return v//12
            blocks=defaultdict(list)
            I=range(len(d))
            for i in I: blocks[C[i],sum(T[i,j,k] for j in I for k in I)].append(i)
            B=list(blocks.values())
            single=[chi(S) for S in B]
            pairs=[chi(A+D) for A,D in combinations(B,2)]
            v=gcd(*single)
            g=gcd(v,*pairs)
            counts[v,g]+=1
            hs=['']*4
            if g!=1:
                assert g==3 and any(len(S) in (3,6) and all(chi([i])==2 for i in S) for S in B)
                assert len(B[0])<3
                fixed=cycles=0
                for S in B:
                    if len(S)<3: fixed+=len(S)
                    else:
                        assert len(S)%3==0 and all(chi([i])==2 or chi([0,i])==8 for i in S)
                        cycles+=len(S)//3
                assert e%6==0
                hs=[fixed,cycles,fixed+cycles,fixed+cycles-e//6]
                out[num]=(d,c,e,hs[2:])
            wr.writerow([num,v,g,json.dumps([[[i+1 for i in S],chi(S)] for S in B]),json.dumps(pairs),*hs])
    assert counts=={(1,1):2620,(2,1):2,(3,1):3,(3,3):10}
    assert {k:t[-1] for k,t in out.items()}=={242:[6,8],1215:[5,9],1306:[5,9],2104:[5,10],3620:[5,11],4415:[4,11],5967:[4,13],5982:[4,13],7664:[3,18],7800:[3,21]}
    print("Extended:",counts)
    return out

def match(d,c,n):
    # Check equality up to row and column permutations, pruning by row sums.
    target=tuple(sum(r)-1 for r in n)
    def perm(k,used):
        if k==len(d):
            if sorted(tuple(v[i] for i in used) for v in c)==sorted(zip(*n)): return used
            return
        for i,w in enumerate(d):
            if w==target[k] and i not in used:
                r=perm(k+1,used+[i])
                if r: return r
    return perm(0,[])

def visit(d,c,indices,e,target,path,records):
    allowed=[]
    for i,n in enumerate(d):
        if any(t[i]>1 for t in c):continue
        old=[t for t in c if t[i]]
        assert len(old)==n+1
        trim=lambda t: t[:i]+t[i+1:]
        new=tuple(trim(t) for t in c if t[i]==0)
        m=tuple(map(sum,zip(*(trim(t) for t in old))))
        D=trim(d)
        _,_,E=invariants(D,new+(m,))
        if e!=E:continue
        assert n==2 and all(sum(t)==2 for t in old)
        S=[j for j,a in enumerate(m) if a]
        assert len(S)==3 and all(m[j]==D[j]==1 for j in S)
        rest=[j for j in range(len(D)) if j not in S]
        dim=tuple(D[j] for j in rest)
        ext=tuple(tuple(t[j] for j in rest) for t in new)
        assert sum(dim)==len(ext)+1
        deg=sum(coefficient(dim,ext).values())
        assert deg>0
        nextpath=path+[indices[i]]
        allowed.append(indices[i])
        records.append([nextpath,[trim(indices)[j] for j in S],deg])
        visit(D,new+(m,),trim(indices),e,target,nextpath,records)
    if not allowed: assert match(d,c,target)
def chains(ten):
    ox=json.loads((p/'oxford_ten.json').read_text())
    with (p/'ten_chains.csv').open('w',newline='') as f:
        table=csv.writer(f)
        table.writerow(['Number','Deleted rows in order (1-based)','Last trilinear support','External curve degree'])
        for num,(d,c,e,hs) in ten.items():
            actions=[]
            visit(d,c,list(range(1,len(d)+1)),e,ox[str(num)],[],actions)
            assert len(actions)==(4 if num in [242,1306,2104,3620] else 1)
            for a in actions:table.writerow([num]+a)
            print(num,hs, [x[0] for x in actions])

if __name__=='__main__':
    assert __debug__, "Run with assertions enabled"
    direct()
    chains(extended())

