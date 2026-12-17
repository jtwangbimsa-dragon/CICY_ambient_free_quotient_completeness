"""Independent Chow arithmetic on the 64 directed pairs and a choice-of-representative test."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
import csv
import json
from forest import HERE, records
from lattice import collect
from sympy import Matrix


def parse(row):
    return (tuple(map(int, row['dimensions'])),
            tuple(tuple(map(int,q)) for q in row['columns'].split()))


@lru_cache(maxsize=160)
def form(shape):
    # Build the class of the intersection from degree zero upwards.
    dims, columns = shape
    n = len(dims)
    I = range(n)
    p = Counter({(0,)*n:1})
    for q in columns:
        out = Counter()
        for m,value in p.items():
            for j in I:
                if q[j] and m[j]<dims[j]:
                    k = m[:j]+(m[j]+1,)+m[j+1:]
                    out[k] += value*q[j]
        p = out
    T = {}
    for i,j,k in product(I,repeat=3):
        T[i,j,k] = p[tuple(dims[h]-(h==i)-(h==j)-(h==k) for h in I)]
    c = []
    for i in I:
        val = sum(T[i,j,k]*sum(q[j]*q[k] for q in columns) for j,k in product(I,repeat=2))
        val -= sum((dims[j]+1)*T[i,j,j] for j in I)
        assert val%2 == 0
        c.append(val//2)
    return T,tuple(c)


def mixed(T,v,w):
    return tuple(sum(T[i,j,k]*x*y for i,x in enumerate(v) if x
                     for j,y in enumerate(w) if y) for k in range(len(v)))


def dot(v,w):
    return sum(x*y for x,y in zip(v,w,strict=True))


def verify(source,target,V):
    T,c = form(source)
    U,b = form(target)
    I = range(len(b))
    assert len(V)==len(b)
    for i,x in enumerate(V):
        assert dot(c,x)==b[i]
        assert all(sum(T[j,k,h]*a for h,a in enumerate(x))>=0
                   for j,k in combinations_with_replacement(range(len(c)),2))
        assert any(mixed(T,x,x)) == any(U[i,i,j] for j in I)
        for j,y in enumerate(V):
            xy = mixed(T,x,y)
            assert min(xy)>=0
            assert all(dot(xy,V[k])==U[i,j,k] for k in I)


def find(source,target,pool):
    # Independent backtracking for this pair, sharing only the exact
    # ellipsoid enumeration used to supply the row candidates.
    T,c=form(source)
    U,b=form(target)
    choices=[[v for v,cube,sq in pool.get(a,[])
              if cube==U[i,i,i] and sq==any(U[i,i,j] for j in range(len(b)))]
             for i,a in enumerate(b)]
    order=sorted(range(len(b)),key=lambda i:len(choices[i]))
    def visit(images):
        if len(images)==len(b):
            return [images[i] for i in range(len(b))]
        i=order[len(images)]
        for x in choices[i]:
            if any(min(mixed(T,x,y))<0 or dot(mixed(T,x,x),y)!=U[i,i,j]
                   for j,y in images.items()): continue
            if any(dot(mixed(T,y,z),x)!=U[i,j,k]
                   for j,y in images.items() for k,z in images.items()): continue
            result=visit(images|{i:x})
            if result: return result
    return visit({})


def audit():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    trees={int(t['tree']):t for t in records('tree_index.csv')}
    reps={int(r['tree']):int(r['matrix']) for r in records('representatives.csv')}
    starts={int(r['Num']):int(r['matrix']) for r in records('starts.csv')}
    assert len(trees)==len(reps)==6893 and set(trees)==set(reps)
    sources={}
    for t,r in trees.items():
        ns=json.loads(r['starts'])
        assert reps[t]==int(r['representative'])
        assert [starts[n] for n in ns]==json.loads(r['start_matrices'])
        if ns:
            assert min(ns)==int(r['first_start']) and starts[min(ns)]==reps[t]
            sources[t]=ns
    assert len(sources)==2217 and sum(len(x) for x in sources.values())==2625
    assert sum(t!=reps[t] for t in trees if t not in sources)==1042
    pairs={(int(r['source']),int(r['target'])) for r in records('other_trees.csv')}
    assert len(pairs)==64 and pairs=={(u,t) for t,u in pairs}
    assert len({t for t,u in pairs})==48
    assert sum(len(sources[t]) for t in {t for t,u in pairs})==52
    t0,u0=[next(t for t,v in sources.items() if n in v) for n in (4774,4846)]
    selected={reps[t] for t,u in pairs}|{reps[t0],reps[u0]}
    subset={}
    target_tree={}
    for row in records('vertices.csv'):
        m,t=int(row['matrix']),int(row['tree'])
        if m in selected: subset[m]=parse(row)
        if t==u0: target_tree[m]=parse(row)
    signs=Counter()
    weight=0
    for r in records('cross_tree_witnesses.csv'):
        t,u=int(r['source']),int(r['target'])
        pairs.remove((t,u))
        assert reps[t]==int(r['source_matrix']) and reps[u]==int(r['target_matrix'])
        V=json.loads(r['target_rows_in_source_basis'])
        verify(subset[reps[t]],subset[reps[u]],V)
        d=int(Matrix(V).det())
        assert d==int(r['determinant'])
        signs[d]+=1
        mass=len(sources[t])*int(trees[u]['size'])
        assert mass==int(r['weight'])
        weight+=mass
    assert not pairs and signs=={-1:33,1:31} and weight==797
    print('64 directed assignments verified in both directions, weight 797, determinant signs',dict(signs))

    # Changing a target inside one tree need not preserve a necessary test.
    x,y=subset[reps[t0]],subset[reps[u0]]
    targets=sorted({a for shape in target_tree.values() for a in form(shape)[1]})
    from math import gcd
    def candidates(M,prices):
        g=gcd(*form(M)[1])
        return collect(*M,[s for s in prices if s%g==0])
    pool=candidates(x,targets)
    assert not find(x,y,pool) and not find(y,x,candidates(y,sorted(set(form(x)[1]))))
    assert len(target_tree)==54 and sources[t0]==[4774] and sources[u0]==[4846]
    examples=[]
    for m,shape in sorted(target_tree.items()):
        if len(shape[0])!=5: continue
        V=find(x,shape,pool)
        if V:
            verify(x,shape,V)
            examples.append((m,V))
    assert examples
    print('4774 and 4846 fail in both directions with the frozen representatives.')
    print('4774 passes for an alternative five-row target in the 54-vertex tree of 4846:',examples[0])


if __name__=='__main__':
    audit()
