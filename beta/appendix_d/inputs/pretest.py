from prepare import *
from permutations_test import primes
from fractions import Fraction as F
from functools import lru_cache
@lru_cache(None)
def harmonic(n,r): return sum(F(1,i**r) for i in range(1,n+1))
def vertical(n,q,T,s):
    c=math.prod(math.factorial(a[s]) for a in q); I=range(len(n))
    A=[sum(a[i]*harmonic(a[s],1) for a in q)-(n[s]+1 if i==s else 0) for i in I]
    p=sum(T[i,j,s]*A[i]*A[j] for i in I for j in I)
    z=sum(harmonic(a[s],2)*sum(T[i,j,s]*a[i]*a[j] for i in I for j in I) for a in q if a[s])
    result=c*(p-z+(n[s]+1)*T[s,s,s])/F(2)
    assert result.denominator==1
    return int(result)
def setup(x):
    d=tuple(x['dim']);q=tuple(zip(*x['rows']))
    T,c,e=invariants(d,q)
    assert e==x['Euler']
    return d,q,T,c,e
