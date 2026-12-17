from pretest import *
import numpy as np
def basis(M):
    # Column elementary operations with determinant +/-1.
    # Each equation cuts the current kernel down by one primitive condition or zero.
    r=len(M); L=[[int(i==j) for j in range(r)] for i in range(r)]
    for i,a in enumerate(M):
        vals=[sum(int(w)*v[j] for j,w in enumerate(a) if w)-v[i] for v in L]
        nz=[j for j,u in enumerate(vals) if u]
        if not nz:continue
        first=nz[0]
        for j in nz[1:]:
            while vals[j]:
                q=vals[first]//vals[j]
                L[first],L[j]=L[j],[v-q*w for v,w in zip(L[first],L[j])]
                vals[first],vals[j]=vals[j],vals[first]-q*vals[j]
        L.pop(first)
    return L
def makeform(x):
    d,q,T,c,e=setup(x);I=range(len(d))
    return np.array([T[t] for t in itertools.product(I,repeat=3)],dtype='int64').reshape([len(d)]*3),np.array(c,dtype='int64'),e
def divs(T,C,e,M):
    B=basis(M)
    assert B
    bound=max(sum(map(abs,v)) for v in B)
    assert max(int(C.max()),int(T.max()),int(-e))*max(1,bound)**3*64<2**62
    L=np.array(B,dtype='int64')
    assert np.array_equal(M@L.T,L.T)
    d=(L@np.einsum('abc,ia->ibc',T,L))@L.T
    c=L@C
    h=2*np.einsum('iii->i',d)+c
    assert not (h%12).any()
    pair=np.einsum('iij->ij',d)+np.einsum('ijj->ij',d)
    assert not (pair%2).any()
    gc=[math.gcd(*map(int,t.flat)) for t in (c,d,h//12,pair//2)]
    return math.gcd(*gc,e//2),gc,B
