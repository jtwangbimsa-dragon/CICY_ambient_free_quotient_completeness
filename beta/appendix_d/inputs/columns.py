from pretest import *
import sys
def getT(x):
    d,q,T,c,e=setup(x); I=range(len(d))
    return [[[T[i,j,k] for k in I] for j in I] for i in I], list(c)

def ellipsoid(T,c):
    import sympy as sp
    m=len(c)
    # Unimodular column Euclidean algorithm, independent of Smith/SymPy.
    U=sp.eye(m); a=list(c)
    for j in range(1,m):
        while a[j]:
            q=a[0]//a[j]
            U[:,0],U[:,j]=U[:,j],U[:,0]-q*U[:,j]
            a[0],a[j]=a[j],a[0]-q*a[j]
    assert abs(U.det())==1 and abs(a[0])==math.gcd(*c)>0
    assert sp.Matrix([c])*U==sp.Matrix([a]) and not any(a[1:])
    return U[:,1:],sp.Matrix(m,m,lambda i,j:sum(T[i][j]))
