"""Test prime-order Picard actions in the transported basis. Python integers only."""
from collections import Counter
import itertools as it, json, csv, math, hashlib
from pathlib import Path
from chow import invariants
def automorphisms(T,c2):
    # Invariants of an ordered pair of indices. No use of the defining equations.
    I=range(len(c2))
    pairs={(i,j):(T[i,i,j],T[i,j,j],tuple(sorted(T[i,j,k] for k in I))) for i,j in it.product(I,repeat=2)}
    color=[(c2[i],T[i,i,i],tuple(sorted((c2[j],pairs[i,j]) for j in I))) for i in I]
    choices=[[j for j in I if color[j]==color[i]] for i in I]
    order=sorted(I,key=lambda i:len(choices[i]))
    prev=[list(it.combinations(order[:i],2)) for i in I]
    sigma=[None]*len(c2)
    seen=set()
    def visit(d):
        if d==len(order):
            yield tuple(sigma);return
        i=order[d]
        for j in choices[i]:
            if j in seen:continue
            if any(pairs[i,a]!=pairs[j,sigma[a]] for a in order[:d]): continue
            if any(T[i,a,b]!=T[j,sigma[a],sigma[b]] for a,b in prev[d]):continue
            sigma[i]=j;seen.add(j)
            yield from visit(d+1)
            seen.remove(j);sigma[i]=None
    return visit(0)
def orbits(s):
    left=set(range(len(s)));o=[]
    while left:
        i=min(left); a=[]
        while i in left:
            left.remove(i); a.append(i); i=s[i]
        assert i==a[0]
        o.append(tuple(sorted(a)))
    return tuple(o)
def primes(k):
    assert k>0
    return [p for p in range(2,k+1) if k%p==0 and all(p%d for d in range(2,math.isqrt(p)+1))]
def divisor(T,c2,e,o):
    # Orbit sums are an integral basis of the fixed lattice.
    pairs=list(it.combinations(o,2))
    def form(a,b,c):return sum(T[t] for t in it.product(a,b,c))
    def chi(a):
        h=sum(c2[i] for i in a)+2*form(a,a,a)
        assert h%12==0
        return h//12
    assert e%2==0
    factors=[abs(e)//2, math.gcd(*(chi(a) for a in o)),
        math.gcd(*(chi(a+b) for a,b in pairs)),
        math.gcd(*(sum(c2[i] for i in a) for a in o)),
        math.gcd(*(form(a,b,c) for a,b,c in it.combinations_with_replacement(o,3)))]
    return factors
