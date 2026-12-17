"""Exact stabilizer chain on the finite set of admissible columns."""
from tight import *
import numpy as np
def build(x,vals):
    n=x['Num'];dim=x['dim'];r=len(dim);I=range(r)
    T,c=getT(x)
    # All array contractions checked to fit within signed 64-bit arithmetic.
    tmax=max(abs(a) for v in T for u in v for a in u)
    A=sorted(set(tuple(v) for pool in vals for v in pool))
    amax=max(sum(map(abs,v)) for v in A)
    assert max(1,tmax,max(c))*amax**3*len(A)**2*r**2<2**62
    idx={a:i for i,a in enumerate(A)}
    base=[idx[tuple(int(i==j) for j in I)] for i in I]
    a=np.array(A,dtype=np.int64); t=np.array(T,dtype=np.int64)
    cc=a@np.array(c,dtype=np.int64)
    z=np.einsum('ijk,ui->ujk',t,a)
    triples=(a@z)@a.T
    # Every candidate and its inverse carries the entire pool into itself.
    # Require nonnegativity for every triple, even those without a base slot.
    mixmin=int((a@z).min())
    if mixmin<0 or triples.min()<0: return None
    pair=triples.sum(axis=2)
    # An invariant of any induced permutation. Tuples and dot products are exact.
    colors=[(int(cc[i]),int(triples[i,i,i]),int(pair[i,i]),tuple(sorted(map(int,pair[i])))) for i in range(len(A))]
    opts=[[k for k in range(len(A)) if colors[k]==colors[b]] for b in base]
    assert all(A[j] in map(tuple,vals[i]) for i in I for j in opts[i])
    pair=pair.tolist(); u=triples.tolist()
    # Additional safe tests for a partial mapping: any row of S entirely
    # in its domain must already map to S. 
    supp=[[(j,v) for j,v in enumerate(row) if v] for row in A]
    def extensions(old,i,k):
        if k in old.values():return False
        b=base[i]
        for j,w in old.items():
            if pair[b][base[j]]!=pair[k][w] or u[b][b][base[j]]!=u[k][k][w] or u[b][base[j]][base[j]]!=u[k][w][w]:return False
        return True
    def triple_ok(old,i,k):
        b=base[i]
        for j,l in itertools.combinations(old,2):
            if u[b][base[j]][base[l]]!=u[k][old[j]][old[l]]:return False
        return True
    def add(old,i,k):
        extended=old|{i:k}
        if not triple_ok(old,i,k):return None
        for s in supp:
            if len(s)<=1 or not any(j==i for j,v in s) or any(j not in extended for j,v in s):continue
            im=tuple(sum(v*A[extended[j]][l] for j,v in s) for l in I)
            if im not in idx:return None
        return extended
    def choose(old):
        best=None
        for i in I:
            if i not in old:
                viable=[k for k in opts[i] if extensions(old,i,k)]
                if not viable:return ([],i)
                if best is None or len(viable)<len(best[0]):best=(viable,i)
        return best
    visits=0
    def solve(old):
        nonlocal visits
        visits+=1
        if len(old)==r:
            M=a[[old[i] for i in I]].T
            P=[idx[tuple(v)] for v in a@M.T]
            assert len(set(P))==len(A) and abs(sp.Matrix(M.tolist()).det())==1
            assert np.array_equal(t,triples[np.ix_(*([[old[i] for i in I]]*3))])
            assert np.array_equal(np.array(c)@M,np.array(c))
            return P
        lst,i=choose(old)
        for k in lst:
            sub=add(old,i,k)
            if sub is not None:
                val=solve(sub)
                if val is not None:return val
        return None
    fix={}; size=1; steps=[]; generators=[]
    for _ in I:
        lst,i=choose(fix)
        orbit=[base[i]]
        for k in lst:
            if k==base[i]:continue
            sub=add(fix,i,k)
            if sub is None:continue
            sol=solve(sub)
            if sol is not None:
                generators.append(sol);orbit.append(k)
        steps.append([i,orbit]);size*=len(orbit)
        fix[i]=base[i]
    return dict(Num=n,order=size,mixed_min=mixmin,min_dSSS=int(triples.min()),base=base,pool=A,chain=steps,gens=generators,visits=visits)
