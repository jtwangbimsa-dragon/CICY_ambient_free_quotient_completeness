"""Finite additional audit of all surviving prime-order free actions on chosen direct presentations.
Run from anywhere after separately reproducing checks/extra/direct/crosscheck.py.
Assumes E1-E3, conormal averaging and connectedness as in Beta §4.2.
"""
import csv,json,math,sys,hashlib
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product,combinations_with_replacement
from functools import lru_cache
out=Path(__file__).resolve().parent
d=out
if not __debug__: raise SystemExit('Assertions required')
def src(p):return list(csv.DictReader((d/p).open()))
def multidegrees(M):return tuple(zip(*M))
def check_higher(n,Q,i):
    """Each row other than i requires selecting all or none of its incident columns by Bott."""
    parts=[{j} for j in range(len(Q))]
    for k in range(len(n)):
        if k==i:continue
        v={j for j,c in enumerate(Q) if c[k]}
        parts=[s for s in parts if not s&v]+[set().union(*(s for s in parts if s&v))]
    for bit in product((0,1),repeat=len(parts)):
        S=set().union(*(a for b,a in zip(bit,parts) if b))
        deg=[sum(Q[j][k] for j in S) for k in range(len(n))]
        if deg[i]>1:continue
        assert all(k==i or h in (0,n[k]+1) for k,h in enumerate(deg))
        height=sum(n[k] for k,h in enumerate(deg) if k!=i and h)
        if height-len(S) in (1,2,3):return False
    return True

def cycles(s,p):
    pool=set(range(len(s)))
    while pool:
        i=min(pool);c=[]
        while i in pool:
            c.append(i);pool.remove(i);i=s[i]
        assert i==c[0] and len(c) in (1,p)
        yield tuple(c)
def orbit(q,s,p):
    val=set()
    for _ in range(p):
        val.add(q);q=tuple(q[i] for i in s)
    assert len(val) in (1,p)
    return val
@lru_cache(None)
def nonzero(caps,terms):
    # Multiplication in the truncated polynomial ring with all coefficients nonnegative.
    left={caps}
    for term in terms:
        left={r[:i]+(r[i]-1,)+r[i+1:] for r in left for i,v in enumerate(term) if v and r[i]}
        if not left:return False
    return True
def probe(n,Q,s,p):
    groups=list(cycles(s,p))
    fixed=[c[0] for c in groups if len(c)==1]
    assert all(n[i]==n[s[i]] for i in range(len(n)))
    assert all((n[i]+1)%p==0 for i in fixed)
    assert all(check_higher(n,Q,i) for i in fixed)
    caps=tuple((n[c[0]]+1)//p-1 if len(c)==1 else n[c[0]] for c in groups)
    move=[];invar=[];qcount=Counter(Q)
    for q,m in qcount.items():
        orb=orbit(q,s,p)
        assert all(qcount[t]==m for t in orb)
        if min(orb)!=q:continue
        F=tuple(sum(q[i] for i in c) for c in groups)
        if len(orb)>1:
            move.extend([F]*m)
        else:
            invar.append((q,F,m))
    profiles=set()
    for v in product(range(p),repeat=len(fixed)):
        profiles.add(tuple(sum(q[i]*z for i,z in zip(fixed,v))%p for q,F,m in invar))
    profiles=sorted(profiles)
    bad=[];checks=0
    for labels in product(*(list(combinations_with_replacement(range(p),m)) for q,F,m in invar)):
        checks+=1
        for a in profiles:
            terms=tuple(move+[F for (q,F,m),k,b in zip(invar,labels,a) for _ in range(k.count(b))])
            if nonzero(caps,terms):break
        else:bad.append(labels)
    return checks,bad
def main():
    table={int(w['Num']):w for w in src('entries.csv')}
    data={int(w['Num']):(tuple(json.loads(w['Ambient dimensions'])),multidegrees(json.loads(w['Chosen configuration matrix']))) for w in src(d.parents[3]/'data/chosen_configurations/01_direct_class_4874.csv')}
    counts=Counter();left=set();candidate=set();stats=Counter()
    byentry=defaultdict(list)
    for row in src('permutations.csv'):
        k=int(row['Num']);s=tuple(json.loads(row['sigma']))
        n,Q=data[k]
        for p in json.loads(row['passing_primes']):

            candidate.add(k)
            if sorted(tuple(q[i] for i in s) for q in Q)!=sorted(Q):
                counts['degree']+=1;continue
            checks,fail=probe(n,Q,s,p)
            stats['tests']+=checks
            counts[p,'undecided' if fail else 'fixed']+=1
            byentry[k].append(dict(p=p,sigma=s,tests=checks,unresolved=fail))
            if fail:
                left.add(k);stats['residual']+=len(fail)
    assert len(candidate)==373 and len(left)==74
    assert counts=={'degree':118,(2,'fixed'):703,(3,'fixed'):6,(2,'undecided'):64,(3,'undecided'):15,(5,'undecided'):74}
    assert stats=={'tests':4593,'residual':169}
    assert sum(r['tests'] for k in candidate-left for r in byentry[k])==1534
    assert left=={k for k,r in table.items() if int(r['listed'])}
    print('all survivors compared to external catalogue',left=={k for k,r in table.items() if int(r['listed'])})
    reference={(int(r['Num']),int(r['p']),tuple(json.loads(r['sigma (0-based)']))):
               (int(r['character distributions']),int(r['unresolved distributions']))
               for r in src('fixed_direct.csv') if r['test']!='degrees'}
    actual={(n,r['p'],r['sigma']):(r['tests'],len(r['unresolved']))
            for n,vs in byentry.items() for r in vs}
    assert len(reference)==862 and reference==actual
    print('PASS: 862/862 exact comparisons, 4593 multiplicity distributions, 169 unresolved.')
if __name__=='__main__':main()
