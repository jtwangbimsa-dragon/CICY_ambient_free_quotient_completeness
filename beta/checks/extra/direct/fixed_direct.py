"""Fixed-point test in the chosen direct-class presentations, Sections 4.2 and 5.
Run crosscheck.py first. Python >=3.10, standard library. No catalogue
flags are used to select candidates or in the actual exclusions.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import csv, json, math, sys

if not __debug__:
    raise SystemExit('Run with assertions enabled.')
base = Path(__file__).resolve().parent

def table(name):
    with (base / name).open(encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f)

@lru_cache(maxsize=2048)
def higher(n, M, i):
    # Koszul twist by e_i. A nonzero Bott term requires the sum
    # on every other row to be either zero or the entire row sum.
    # At i only sums 0,1 can contribute. Traverse all subsets.
    masks = [sum(1<<k for k,t in enumerate(r) if t) for r in M]
    double = sum(1<<k for k,t in enumerate(M[i]) if t>=2)
    assert all(sum(r)==d+1 for r,d in zip(M,n))
    for s in range(1, 1 << len(M[0])):
        if s & double or (s & masks[i]).bit_count()>1:
            continue
        h = -s.bit_count()
        for j, mask in enumerate(masks):
            if i==j or not (mask & s):
                continue
            if mask & s != mask:
                break
            h += n[j]
        else:
            if h in (1,2,3):
                raise ValueError(('Higher term',n,M,i,s,h))
    return True

def distributions(m,p):
    # Weak compositions of m into p labelled character multiplicities.
    if p==1:
        yield (m,)
    else:
        for k in range(m+1):
            for u in distributions(m-k,p-1):
                yield (k,)+u

@lru_cache(maxsize=8192)
def nonzero(dims, factors):
    # Expand a column as one hyperplane in some row of positive degree.
    # Test for any monomial in the product below the row capacities.
    slot = [i for i,d in enumerate(dims) for _ in range(d)]
    match = [-1]*len(slot)
    def assign(j,seen):
        for k,i in enumerate(slot):
            if k not in seen and factors[j][i]:
                seen.add(k)
                if match[k]<0 or assign(match[k],seen):
                    match[k]=j
                    return True
        return False
    return all(assign(j,set()) for j in range(len(factors)))

def test(n,M,s,p):
    assert p>1 and all(p % k for k in range(2,math.isqrt(p)+1))
    assert sorted(s)==list(range(len(n)))
    Q=Counter(zip(*M))
    def act(q):
        return tuple(q[j] for j in s)
    assert act(n)==n
    if Counter({act(q):m for q,m in Q.items()}) != Q:
        return 'degrees',0,0
    rows=[]
    for i in range(len(n)):
        j=i
        orbit=[]
        for _ in range(p):
            orbit.append(j)
            j=s[j]
        assert j==i
        if min(orbit)==i:
            rows.append(tuple(sorted(set(orbit))))
    fixed = [r[0] for r in rows if len(r)==1]
    for i in fixed:
        assert higher(n,M,i) and (n[i]+1)%p==0
    dims=tuple(n[r[0]] if len(r)==p else (n[r[0]]+1)//p-1 for r in rows)
    def restriction(q):
        return tuple(sum(q[i] for i in r) for r in rows)
    moving=[]
    invariant=[]
    pending=set(Q)
    while pending:
        q=min(pending)
        if act(q)==q:
            invariant.append(q)
            pending.remove(q)
        else:
            moving.extend([restriction(q)]*Q[q])
            for _ in range(p):
                pending.remove(q)
                q=act(q)
    assert not pending
    # Coordinates on a cyclically permuted orbit can be chosen so
    # that their action is a pure permutation. Its fixed diagonal
    # contributes the trivial fibre character. Fixed rows contribute
    # all p characters by vanishing and holomorphic Lefschetz.
    profiles={tuple(sum(q[i]*a for i,a in zip(fixed,w))%p for q in invariant)
              for w in product(range(p),repeat=len(fixed))}
    tests=remaining=0
    for mu in product(*(distributions(Q[q],p) for q in invariant)):
        tests+=1
        for fibre in sorted(profiles):
            factors=moving.copy()
            for q,chi,m in zip(invariant,fibre,mu):
                factors.extend([restriction(q)]*m[chi])
            if nonzero(dims,tuple(factors)):
                break
        else:
            remaining+=1
    return ('unresolved' if remaining else 'fixed'),tests,remaining

def main():
    data={int(r['Num']):(tuple(json.loads(r['Ambient dimensions'])),
         tuple(map(tuple,json.loads(r['Chosen configuration matrix']))))
          for r in table(base.parents[3]/'data/chosen_configurations/01_direct_class_4874.csv')}
    assert len(data)==4874
    triples={}
    for row in table('permutations.csv'):
        k=int(row['Num'])
        s=tuple(json.loads(row['sigma']))
        for p in json.loads(row['passing_primes']):
            key=(k,p,s)
            assert key not in triples
            triples[key]=test(*data[k],s,p)
    tested={k for k,_,_ in triples}
    left={k for (k,p,s),v in triples.items() if v[0]=='unresolved'}
    assert (len(tested),len(triples))==(373,980)
    c=Counter(v[0] for v in triples.values())
    assert c==dict(degrees=118,fixed=709,unresolved=153), c
    assert sum(x[1] for x in triples.values())==4593
    assert sum(x[2] for x in triples.values())==169
    assert len(left)==74
    # Cross-check only after all decisions have been made.
    catalogue={int(r['Num']) for r in table('entries.csv') if int(r['listed'])}
    assert catalogue==left
    with (base/'fixed_direct.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['Num','p','sigma (0-based)','test','character distributions','unresolved distributions'])
        for (k,p,s),v in sorted(triples.items()):
            w.writerow([k,p,json.dumps(s,separators=(',',':')),*v])
    print('Triples:',dict(c),'character distributions:',sum(v[1] for v in triples.values()))
    print('Entries after the deformation test:',len(tested),'after fixed points:',len(left))
    print('Excluded on the chosen presentations:',len(data)-len(left))
if __name__=='__main__':
    main()
