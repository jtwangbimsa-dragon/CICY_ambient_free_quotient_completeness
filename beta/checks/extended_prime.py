"""Chosen presentations only. Recompute Section 4.2 from the 2635 matrices.
No saved list of permutations or group orders is an input.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt
from check import load, invariants, p as root
import json,csv

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

def primes(m):
    assert m>0
    for p in range(2,isqrt(m)+1):
        if m%p==0:
            yield p
            while m%p==0:m//=p
    if m>1:yield m

def group(d,Q):
    # Any row permutation preserving the columns preserves every
    # projected multiset. At full depth this condition is exact.
    I=tuple(range(len(d)))
    tags=[(d[i],tuple(sorted((q[i],sum(q)) for q in Q))) for i in I]
    choices=[[j for j in I if tags[j]==tags[i]] for i in I]
    order=sorted(I,key=lambda i:len(choices[i]))
    def profile(lines):
        return sorted(tuple(q[i] for i in lines) for q in Q)
    patterns=[profile(order[:k+1]) for k in I]
    def search(im):
        k=len(im)
        if k==len(I):
            yield tuple(im[order.index(i)] for i in I)
            return
        for j in choices[order[k]]:
            if j not in im and profile(im+[j])==patterns[k]:
                yield from search(im+[j])
    return tuple(search([]))

def cycles(s):
    todo=set(s)
    while todo:
        i=min(todo)
        u=[]
        while i in todo:
            todo.remove(i);u.append(i);i=s[i]
        assert i==u[0]
        yield tuple(u)

def key(s,perms):
    def conjugate(t,s):
        return tuple(t[s[t.index(i)]] for i in range(len(s)))
    inv=tuple(s.index(i) for i in range(len(s)))
    return min(conjugate(g,t) for g in perms for t in [s,inv])

def verify_fixed(d,Q,s,orbits):
    # One equation from each moving orbit. The restricted product
    # is the point class in the cases with fixed columns.
    moving=[]
    kept=Counter()
    def pull(q):return tuple(q[i] for i in s)
    for q,m in Counter(Q).items():
        if pull(q)==q:kept[q]=m
        elif min(q,pull(q),pull(pull(q)))==q:moving.extend([q]*m)
    nr=tuple(d[B[0]] if len(B)==3 else (d[B[0]]+1)//3-1 for B in orbits)
    if not kept:return 0,0
    f={nr:1}
    for q in moving:
        h=Counter()
        for r,u in f.items():
            for j,B in enumerate(orbits):
                degree=sum(q[i] for i in B)
                if r[j]>0 and degree:
                    h[r[:j]+(r[j]-1,)+r[j+1:]]+=degree*u
        f=h
    assert f=={(0,)*len(nr):1}
    assert len(kept)==1
    q,m=next(iter(kept.items()))
    fibres=3 if any(q[B[0]]%3 for B in orbits if len(B)==1) else 1
    assert m==fibres
    return m,fibres

def main():
    by_id={}
    counts=Counter()
    rows=[]
    for no,(d,Q) in load(2):
        counts['entries']+=1
        T,c,e=invariants(d,Q)
        assert e<0 and e%2==0
        def chi(u):
            index=2*sum(T[j] for j in product(u,repeat=3))+sum(c[i] for i in u)
            assert index%12==0
            return index//12
        normal=sum(chi(tuple(i for i,k in enumerate(q) for _ in range(k))) for q in Q)
        perms=group(d,Q)
        for s in perms:
            C=tuple(cycles(s))
            for p in primes(-e//2):
                if not all(len(u) in (1,p) for u in C):continue
                counts['tested']+=1
                if any(chi(u)%p for u in C):continue
                if any(chi(u+v)%p for u,v in combinations(C,2)):continue
                counts['passed']+=1
                m=gcd(normal,e//2)
                assert p==3 and m in (3,6)
                for i in range(len(d)):
                    if i==s[i]:
                        assert sum(T[i,i,j] for j in range(len(d)))>0
                        assert chi((i,))==d[i]+1 and (d[i]+1)%3==0
                a,b=verify_fixed(d,Q,s,C)
                rep=key(s,perms)
                assert by_id.setdefault(no,rep)==rep
                rows.append([no,p,json.dumps(s),m,a,b,len(C),len(C)-e//6])
    assert counts==dict(entries=2635,tested=7926,passed=22),counts
    assert set(by_id)=={242,1215,1306,2104,3620,4415,5967,5982,7664,7800}
    with (root/'extended_prime.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['Num','prime','permutation (0-based)','normal gcd','fixed equations','distinct fibre characters','h11','h21'])
        w.writerows(rows)
    print(dict(counts),'conjugacy classes up to inversion:',len(by_id))
if __name__=='__main__':main()
