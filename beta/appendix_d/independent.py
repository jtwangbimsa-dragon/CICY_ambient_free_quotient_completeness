"""A second calculation for the 67 obstructions and the three new exclusions."""
from check import *
sys.path.insert(0,str(small))
from crosscheck import koszul
from functools import lru_cache
import sympy as sp

def divisibility(T,C,e,sets):
    def d(i,j,k):return sum(T[u] for u in it.product(i,j,k))
    def chi(a):
        x=2*d(a,a,a)+sum(C[i] for i in a)
        assert x%12==0
        return x//12
    return [e//2]+[sum(C[i] for i in v) for v in sets]+[d(*v) for v in it.combinations_with_replacement(sets,3)]+[chi(v) for v in sets]+[chi(a+b) for a,b in it.combinations(sets,2)]

# Build the permutation by cycles. Use only dimensions and diagonal pair
# entries to prune. Compare the whole cubic for complete permutations.
def order_p(d,T,C,e,p):
    I=tuple(range(len(d)))
    sig=lambda a,b:(T[a,a,b],T[a,b,b])
    possible={i:(d[i],C[i],T[i,i,i],sorted((d[j],sig(i,j))for j in I)) for i in I}
    def search(rem,perm,blocks):
        if not rem:
            s=tuple(perm[i]for i in I)
            if s==I:return
            if any(T[v]!=T[tuple(perm[i]for i in v)] for v in it.combinations(I,3)):return
            if all(z%p==0 for z in divisibility(T,C,e,blocks)):yield s,len(blocks)
            return
        i=min(rem)
        avail=[j for j in rem if i!=j and possible[i]==possible[j]]
        for tail in it.chain([()],it.permutations(avail,p-1)):
            cycle=(i,)+tail
            v=perm|dict(zip(cycle,cycle[1:]+cycle[:1]))
            if any(sig(a,b)!=sig(v[a],v[b]) for a in cycle for b in v):continue
            if any(z%p for z in divisibility(T,C,e,[cycle])):continue
            yield from search(rem-set(cycle),v,blocks+[cycle])
    return dict(search(set(I),{},[]))

def check_obstructions():
    ix=chi_count=0;seen=set()
    for row in read(W/'chosen_311.csv'):
        n,rep=map(int,row[:2]);g,kind=row[4],row[8]
        if kind not in ('Group','Index','Picard rank'):continue
        ix+=1
        M=X[n]['rows'];d,q=cfg(M)
        T,C,e2,z=koszul(d,M);chi_count+=z
        oldT,oldC,olde=invariants(d,q)
        assert olde==-2*e2 and C==oldC and all(oldT[k]==v for k,v in T.items())
        I=tuple(range(len(d)))
        if kind=='Index':
            R=tuple(int(a)-1 for a in row[11].split());p=int(g[1:])
            def index(S):
                a=2*sum(T[j] for j in it.product(S,repeat=3))+sum(C[i]for i in S)
                assert a%12==0
                return a//12
            S=tuple(i for i in I if d[i]==int(row[9]))
            if row[10]!='all':
                sig=lambda i:tuple(sorted(index([i,k]) for k in S if k!=i))
                S=tuple(i for i in S if sig(i)==sig(R[0]))
            assert set(S)==set(R) and index(R)==int(row[12]) and index(R)%p
            continue
        if rep in seen:continue
        seen.add(rep)
        assert math.gcd(*divisibility(T,C,olde,[(i,) for i in I]))==1
        A=order_p(d,T,C,olde,2)
        if g=='C2':
            assert int(row[5]) not in A.values()
        elif g=='V4':
            assert not any(compose(a,b) in A for a,b in it.combinations(A,2))
        else:
            assert g=='C6'
            B3=order_p(d,T,C,olde,3)
            for a in A:
                for b in B3:
                    if compose(a,b)!=compose(b,a):continue
                    u=compose(a,b)
                    assert any(z%6 for z in divisibility(T,C,olde,list(orbits(u))))
    assert ix==67
    print('Verified obstructions on',ix,'entries by Koszul indices and cycle search;',chi_count,'index evaluations.')

# Enumerate compatible column tuples directly, without the stabilizer chain.
# Only fixed lattice vectors actually exhibited are needed to discard a map.
def full_columns(x):
    d,q,T,c,e=setup(x); m=len(d);I=tuple(range(m))
    pools=make(x)
    @lru_cache(None)
    def cube(a,b,z):
        return sum(a[i]*b[j]*z[k]*T[i,j,k] for i in I if a[i] for j in I if b[j] for k in I if z[k])
    order=sorted(I,key=lambda i:len(pools[i]))
    def search(old):
        if len(old)==m:
            A=sp.Matrix([old[i] for i in I]).T
            if abs(A.det())==1:yield A
            return
        i=order[len(old)]
        for v in pools[i]:
            if v in old.values():continue
            w=old|{i:v}
            if any(cube(v,w[j],w[k])!=T[i,j,k] for j,k in it.combinations_with_replacement(w,2)):continue
            yield from search(w)
    return search({})

def test_fixed():
    given=json.loads((W/'lattice_checks.json').read_text())
    for v in given:
        n=v['entry']
        if n==6502:continue
        x=X[n];d,q,T,C,e=setup(x)
        # Invariance of each vector is checked exactly. Kernel vectors with
        # denominators cleared need not span a saturated lattice to eliminate.
        m=len(d);I=range(m);E=sp.eye(m);ct=0;kept=[]
        for A in full_columns(x):
            ct+=1
            if A==E:continue
            B=A;order=1
            while B!=E:
                B=B*A;order+=1
                assert order<=384
            if not sp.isprime(order):continue
            p=int(order);ex=[]
            for f in (A-E).nullspace():
                w=f*math.lcm(*(int(y.q) for y in f))
                ex.append(w)
            if p==2:ex += list((A+E).columnspace())
            assert all((A-E)*w==sp.zeros(m,1)for w in ex)
            def tri(a,b,c):
                return sum(T[i,j,k]*int(a[i])*int(b[j])*int(c[k]) for i in I if a[i]for j in I if b[j]for k in I if c[k])
            def ch(a):return sum(int(a[i])*C[i]for i in I)
            def chi(a):
                v=2*tri(a,a,a)+ch(a)
                assert v%12==0
                return v//12
            if (e//2)%p or any(ch(u)%p or chi(u)%p for u in ex):continue
            if any(tri(*t)%p for t in it.combinations_with_replacement(ex,3)):continue
            if any(chi(u+w)%p for u,w in it.combinations(ex,2)):continue
            kept.append(A.tolist())
        print('Direct check',n,ct,len(kept),flush=True)
        assert sorted(kept)==sorted(v['matrix_columns_are_images'])
if __name__=='__main__':
    check_obstructions()
    test_fixed()
