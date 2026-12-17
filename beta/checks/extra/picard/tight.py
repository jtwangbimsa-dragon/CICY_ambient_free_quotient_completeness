from columns import *
import sympy as sp
def pts(P,h,r):
    m=P.rows
    L,D=P.LDLdecomposition(hermitian=False); assert P==L*D*L.T
    coef=[];w=[]
    for i in range(m):
        a=list(L[:,i])+[-(L.T*h)[i]]
        s=math.lcm(*(int(u.q) for u in a))
        coef.append([int(v*s) for v in a])
        w.append(D[i,i]/s**2)
    den=math.lcm(int(r.q),*(int(u.q) for u in w))
    energy=int(den*r); w=[int(den*t) for t in w]
    assert min(w)>0
    z=[0]*m
    def visit(i,k):
        if i<0:
            yield tuple(z);return
        row=coef[i];step=row[i]
        shift=row[-1]+sum(row[j]*z[j] for j in range(i+1,m))
        a=math.isqrt(k//w[i])
        for x in range(-((a+shift)//step),1+(a-shift)//step):
            z[i]=x
            yield from visit(i-1,k-w[i]*(x*step+shift)**2)
    yield from visit(m-1,energy)
def make(x):
    start=time.time(); T,c=getT(x)
    ker,form=ellipsoid(T,c)
    P=-ker.T*form*ker; Pi=P.inv()
    kerT=[[(j,int(v)) for j,v in enumerate(row) if v] for row in ker.tolist()]
    m=len(T);I=range(m)
    by={}
    for i in I:
        key=(c[i],T[i][i][i])
        if key in by:continue
        v=ker.T*form[:,i];h=Pi*v;r=form[i,i]+(v.T*h)[0]
        pool=[];N=0
        for z in pts(P,h,r):
            N+=1
            a=tuple(int(i==u)+sum(f*z[j] for j,f in vec) for u,vec in enumerate(kerT))
            if math.gcd(*a)!=1:continue
            b=[(j,w) for j,w in enumerate(a) if w]
            squares=[sum(w*u*T[j][l][k] for j,w in b for l,u in b) for k in I]
            if min(squares)<0 or sum(squares[j]*w for j,w in b)!=key[1]:continue
            if any(sum(w*T[j][k][l] for j,w in b)<0 for k in I for l in range(k,m)):continue
            assert c[i]==sum(w*c[j] for j,w in b)
            pool.append(a)
        by[key]=sorted(pool)

    return [by[(c[i],T[i][i][i])] for i in I]
