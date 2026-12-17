import math
def primes(k):
    assert k>0
    return [p for p in range(2,k+1) if k%p==0 and all(p%d for d in range(2,math.isqrt(p)+1))]