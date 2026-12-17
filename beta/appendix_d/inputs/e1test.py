from screen import *
def nulls(A,p):
    A=A.copy()%p
    r=0; n=A.shape[1]
    piv=[]
    for i in range(n):
        hit=np.where(A[r:,i])[0]
        if not len(hit):continue
        j=hit[0]+r
        A[[r,j]]=A[[j,r]]; A[r]=(pow(int(A[r,i]),-1,p)*A[r])%p
        col=A[:,i].copy();col[r]=0
        A=(A-col[:,None]*A[r][None,:])%p
        piv.append(i);r+=1
    free=sorted(set(range(n))-set(piv))
    for y in itertools.product(range(p),repeat=len(free)):
        if next((t for t in y if t),0)!=1:continue
        v=np.zeros(n,dtype='int64');v[free]=y;v[piv]=(-A[:r,free]@v[free])%p
        yield v
def candidates(x,H,curves):
    T,c,e=makeform(x);m=len(T);I=range(m)
    import sympy as sp
    from sympy.matrices.normalforms import smith_normal_form
    A=np.array([T[i,j] for i,j in itertools.combinations_with_replacement(I,2)]+[c]+[[int(i==j) for i in I] for j in I if H[j]]+curves,dtype='int64')
    snf=smith_normal_form(sp.Matrix(A.tolist()),domain=sp.ZZ)
    ix=math.prod(abs(int(snf[i,i])) for i in I)
    survivors=[]
    for p in primes(ix):
        for v in nulls(A,p):
            sq=v@(v@T)
            cube=int(v@sq)
            if any(sq%(p*p)) or cube%p**3:continue
            if (2*(cube//(p**3))+int(c@v)//p)%12:continue
            if any((sq//(p*p)+v@np.einsum('ijj->ij',T)//p)%2):continue
            survivors.append((p,v.tolist()))
    return ix,survivors
