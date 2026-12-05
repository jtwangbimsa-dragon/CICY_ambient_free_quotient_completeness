#!/usr/bin/env python3
"""Small independent checker. Does not import the audit implementation.

Intersection coefficients are obtained by a memoized assignment recurrence,
not by the audit program's expanded Chow polynomial. Mod-p irreducibility is
checked by trying every projective point of P1(F_p).
"""
import itertools
import json
import math
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2] if len(HERE.parents)>2 else HERE.parent
DATA=ROOT/"release_staging/CICY_ambient_free_quotient_completeness_github/data/cicy_criteria_input_7820.jsonl"
if DATA.exists():
    records={r['Num']:r for r in map(json.loads,DATA.read_text().splitlines())}
else:
    records={r['Num']:r for r in json.loads((HERE/'input_snapshot.json').read_text())['configurations']}
certs=json.loads((HERE/'root_product_tests.json').read_text())['candidate_results']
checked=0
independent_tensors={}
for key,entry in certs.items():
    num=int(key)
    rows=records[num]['working_conf']
    ns=tuple(sum(row)-1 for row in rows)
    cols=tuple(zip(*rows))
    m=len(ns)

    @lru_cache(None)
    def coefficient(k, exponents):
        if min(exponents)<0 or sum(exponents)!=k:return 0
        if k==0:return 1
        ans=0
        for i,a in enumerate(cols[k-1]):
            if a and exponents[i]:
                e=list(exponents);e[i]-=1
                ans+=a*coefficient(k-1,tuple(e))
        return ans

    def triple(i,j,k):
        e=list(ns)
        for a in (i,j,k):e[a]-=1
        return coefficient(len(cols),tuple(e))

    d=[[[triple(i,j,k) for k in range(m)] for j in range(m)] for i in range(m)]
    assert d==entry['cubic_tensor'],num
    c=[]
    for k in range(m):
        twice=sum((sum(q[i]*q[j] for q in cols)-(ns[i]+1 if i==j else 0))*d[i][j][k]
                  for i in range(m) for j in range(m))
        assert twice%2==0
        c.append(twice//2)
    assert c==entry['c2'],num
    independent_tensors[num]=(d,c)
    f=entry['irreducibility_certificate']
    if f is not None:
        p,v,w=f['prime'],f['v'],f['w']
        assert p==101
        assert sum(a*b for a,b in zip(c,v))==sum(a*b for a,b in zip(c,w))==0
        def cubic(a,b,e):
            return sum(a[i]*b[j]*e[k]*d[i][j][k] for i in range(m) for j in range(m) for k in range(m))
        coefficients=[cubic(v,v,v),3*cubic(v,v,w),3*cubic(v,w,w),cubic(w,w,w)]
        assert coefficients==f['binary_coefficients']
        for x,y in [(1,0)]+[(t,1) for t in range(p)]:
            assert sum(coefficients[j]*x**(3-j)*y**j for j in range(4))%p!=0,num
        checked+=1
    coefficient.cache_clear()
assert checked==45,checked
print('Independent raw-configuration tensors and c2:',len(certs))
print('Irreducibility certificates checked:',checked)
print('No CAS polynomial factorization was used by this checker.')

# Independent exact ellipsoid check: Fraction elimination and scalar Python
# integer loops, not SymPy matrix routines or NumPy batch enumeration.
def inverse(a):
    n=len(a)
    b=[[F(x) for x in row]+[F(i==j) for j in range(n)] for i,row in enumerate(a)]
    for j in range(n):
        p=next(i for i in range(j,n) if b[i][j])
        b[j],b[p]=b[p],b[j]
        t=b[j][j];b[j]=[x/t for x in b[j]]
        for i in range(n):
            if i!=j:
                t=b[i][j];b[i]=[x-t*y for x,y in zip(b[i],b[j])]
    return [row[n:] for row in b]

def bilinear(a,x,y):
    return sum(x[i]*a[i][j]*y[j] for i in range(len(x)) for j in range(len(y)))

ellipsoids=json.loads((HERE/'square_zero_lattice_tests.json').read_text())['results']
assert set(map(int,ellipsoids))=={6748,6796,6857,6888,6922}
for key,entry in ellipsoids.items():
    num=int(key);d,c=independent_tensors[num];m=len(c)
    B=[[sum(d[i][j]) for j in range(m)] for i in range(m)]
    pivot=entry['pivot'];other=[j for j in range(m) if j!=pivot]
    v0=[F(24,c[pivot]) if i==pivot else F(0) for i in range(m)]
    basis=[]
    for j in other:
        k=[F(0)]*m;k[j]=1;k[pivot]=-F(c[j],c[pivot]);basis.append(k)
    H=[[-bilinear(B,k,l) for l in basis] for k in basis]
    assert H==[[F(x) for x in row] for row in entry['H']]
    # Successive Schur complements certify positive definiteness and minors.
    a=[row[:] for row in H];minor=F(1);minors=[]
    for j in range(m-1):
        assert a[j][j]>0
        minor*=a[j][j];minors.append(minor)
        for r in range(j+1,m-1):
            for s in range(j+1,m-1):
                a[r][s]-=a[r][j]*a[j][s]/a[j][j]
    assert minors==list(map(F,entry['positive_leading_minors']))
    inv=inverse(H)
    b=[bilinear(B,k,v0) for k in basis]
    h=[sum(inv[i][j]*b[j] for j in range(m-1)) for i in range(m-1)]
    R=bilinear(B,v0,v0)+sum(x*y for x,y in zip(b,h))
    assert h==list(map(F,entry['centre'])) and R==F(entry['R'])
    bounds=[]
    for j in range(m-1):
        radius_squared=R*inv[j][j]
        den=h[j].denominator;numh=h[j].numerator
        bound_squared=radius_squared*den*den
        T=math.isqrt(bound_squared.numerator//bound_squared.denominator)
        bounds.append([math.ceil(F(numh-T,den)),math.floor(F(numh+T,den))])
    assert bounds==entry['bounds']
    assert math.prod(b-a+1 for a,b in bounds)==entry['box_size']
    points=[];boundary=[];isotropic=[]
    for z in itertools.product(*(range(a,b+1) for a,b in bounds)):
        numerator=24-sum(c[j]*u for j,u in zip(other,z))
        if numerator%c[pivot]:continue
        v=[0]*m
        for j,u in zip(other,z):v[j]=u
        v[pivot]=numerator//c[pivot]
        q=bilinear(B,v,v)
        if q>=0:points.append(v)
        if q==0:
            boundary.append(v)
            if all(sum(d[i][j][k]*v[i]*v[j] for i in range(m) for j in range(m))==0
                   for k in range(m)):
                isotropic.append(v)
    assert points==entry['points'] and boundary==entry['boundary']
    assert isotropic==entry['square_zero'] and len(isotropic)==11
    print('Independent exhaustive ellipsoid:',key,len(points),len(boundary),len(isotropic))
