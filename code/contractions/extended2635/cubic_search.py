"""Second search. Only raw starting matrices are used.
Build a matrix from the set of deleted original row labels, not from a chain or the previous graph.
Admit a row precisely when its merged degree has zero cube on the STARTING threefold.
"""
from pathlib import Path
from itertools import combinations_with_replacement,product
from collections import Counter,defaultdict
import json,csv
from functools import lru_cache
out=Path(__file__).resolve().parent/'results'
def root_product(M):
    # Coefficients of product of all columns in the truncated ambient Chow ring.
    d=tuple(sum(x)-1 for x in M)
    poly={(0,)*len(M):1}
    for col in sorted(zip(*M), key=lambda x:sum(bool(a) for a in x)):
        new=defaultdict(int)
        for i,u in enumerate(col):
            if u:
                for a,z in poly.items():
                    if a[i]<d[i]:
                        p=a[:i]+(a[i]+1,)+a[i+1:]
                        new[p]+=z*u
        poly=new
    T={}
    for a,z in poly.items():
        ijk=tuple(i for i,h in enumerate(a) for _ in range(d[i]-h))
        assert len(ijk)==3
        T[ijk]=z
    assert T
    return T
def rep(M,deleted):
    # The columns of the quotient are connected components after identifying
    # all original columns incident to each deleted row.
    orig=[{j} for j in range(len(M[0]))]
    for i in deleted:
        A={j for j,x in enumerate(M[i]) if x}
        hits=[b for b in orig if b&A]
        orig=[b for b in orig if not(b&A)]+[set.union(*hits)]
    L=[i for i in range(len(M)) if i not in deleted]
    rows=[tuple(sum(M[i][j] for j in block) for block in orig) for i in L]
    assert all(sum(M[i])==sum(r) for r,i in zip(rows,L))
    codes=sorted(''.join(map(str,v)) for v in zip(*rows))
    assert all(len(c)==len(L) for c in codes)
    return L,rows,'.'.join(codes)
def examine(n,mode,M,f):
    T=root_product(M)
    @lru_cache(None)
    def cube(items):
        u=dict(items)
        return sum((1 if a==c else 3 if a==b or b==c else 6)*u[a]*u[b]*u[c]*T.get((a,b,c),0)
            for a,b,c in combinations_with_replacement(sorted(u),3))
    @lru_cache(None)
    def visit(deleted):
        L,R,s=rep(M,deleted)
        moves=[]; cc=[-1]*len(L)
        for i,row in enumerate(R):
            if max(row)!=1:continue
            idx=[a for a,x in enumerate(row) if x]
            assert len(idx)>=2
            vv=[sum(r[j] for j in idx) for r in R]
            cc[i]=cube(tuple((k,vv[j]) for j,k in enumerate(L) if j!=i and vv[j]))
            if cc[i]==0:moves.append(L[i])
        tv=[T.get(t,0) for t in combinations_with_replacement(L,3)]
        print(n,mode,','.join(str(i+1) for i in deleted),s,','.join(map(str,cc)),','.join(map(str,tv)),sep='\t',file=f)
        cnt=Counter();last=Counter()
        if not moves:last[0]=1
        for i in moves:
            child=tuple(sorted(deleted+(i,)))
            sub,terminal=visit(child)
            cnt[1]+=1
            for j,z in sub.items():cnt[j+1]+=z
            for j,z in terminal.items():last[j+1]+=z
        return cnt,last
    paths,maximal=visit(())
    nr=visit.cache_info().currsize
    visit.cache_clear();cube.cache_clear()
    assert paths
    return [n,mode,nr,max(paths),sum(paths.values()),sum(maximal.values())]
def main():
    info=[]
    with (out/'cubic_states.tsv').open('w') as f:
        for l in (out/'catalogue.jsonl').read_text().splitlines():
            q=json.loads(l)
            for mode in (['C','F'] if q['graph'] else ['C']):
                info.append(examine(q['num'],mode,q[mode],f))
            if len(info)%500==0:print('roots',len(info),flush=True)
    with (out/'cubic_counts.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['Num','mode','deletion_subsets','depth','paths','maximal']);w.writerows(info)
    for tag in ['C','F']:
        print(tag,[sum(x[i] for x in info if x[1]==tag) for i in [2,4,5]])
if __name__=='__main__':main()
