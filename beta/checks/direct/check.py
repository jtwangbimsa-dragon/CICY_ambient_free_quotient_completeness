"""Verify the reduced targets of the 4874 direct-class entries, using integer arithmetic."""
import sys, json, csv, hashlib, tempfile, os, subprocess
from collections import Counter, defaultdict
from pathlib import Path
from math import comb
from allcores import generate
from burnside import all_count
from enumerate_moves import canonical, pack
from chow import invariants

if not __debug__:
    raise SystemExit('Assertions must be enabled.')
root = Path(__file__).resolve().parent

def rows(p):
    with p.open(encoding='utf-8-sig') as f:
        yield from csv.DictReader(f)

def matrices(path, key, data):
    result = {}
    for row in rows(path):
        label = int(row[key])
        n = json.loads(row['Ambient dimensions'])
        q = json.loads(row[data])
        assert label not in result and len(n)==len(q) and len(set(map(len,q)))==1
        result[label] = pack(n,zip(*q))
    return result

def high(A):
    return tuple(sorted(n for n in A[0] if n>=4))

def step(A,op,i,j):
    d,Q = A
    if op=='alpha':
        drop = lambda a: a[:i]+a[i+1:]
        P = [drop(q) for q in Q if not q[i]]
        U = [drop(q) for q in Q if q[i]]
        assert len(U)==d[i]+1 and all(q[i]<=1 for q in Q) and all(map(any,U))
        a=drop(d)
        assert sum(a)==len(P)+4 and 0<j<1<<len(a)
        I=[r for r in range(len(a)) if (j>>r)&1]
        hits=lambda V:sum(any(q[r] for r in I) for q in V)
        assert sum(a[r] for r in I)>hits(P)+2*hits(U)
        return pack(a,P+[tuple(map(sum,zip(*U)))])
    assert op in ('kappa','zeta') and i!=j and d[i]==1 and d[j]>=2
    u=tuple(2*(k==i)+(k==j) for k in range(len(d)))
    assert Q.count(u)==1
    p=[q for q in Q if q!=u]
    assert all(not q[i] for q in p)
    if op=='kappa':
        return pack(d[:j]+(d[j]+1,)+d[j+1:],p+[tuple(min(1,x) for x in u)]*2)
    assert d[j]==2
    return pack(d[:j]+(1,)+d[j+1:],[q[:i]+(q[j],)+q[i+1:] for q in p])

def verify_tables(S,T,start,parent,kept,excluded,changed):
    ops={}
    for r in rows(root/'edges.csv'):
        choices={'alpha':('contraction','splitting'),
                 'kappa':('graph embedding','graph return'),
                 'zeta':('zeta to rulings','zeta to (2,1)')}
        ops[int(r['child'])]=choices[r['kind']][r['reverse']=='true']
    totals=Counter()
    for i,j in kept:
        totals[i,'kept']+=1
    for i,j in excluded:
        totals[i,'excluded']+=1
    for i,j in changed:
        totals[i,'changed']+=1
    seen=set()
    for r in rows(root/'entry_counts.csv'):
        i,a,n,u,v,m=map(int,r.values())
        assert i not in seen and start[i]==a and n==u+v
        assert (u,v,m)==tuple(totals[i,t] for t in ['excluded','kept','changed'])
        seen.add(i)
    assert seen==set(S)
    seen.clear()
    for r in rows(root/'reachable.csv'):
        i,a,j=(int(r[k])for k in ['Num','Start label','Target label'])
        assert (i,j)not in seen and (i,j)in kept and a==start[i]
        seen.add((i,j))
        d,q=json.loads(r['Ambient dimensions']),json.loads(r['Configuration matrix'])
        assert pack(d,zip(*q))==T[j]
        assert int(r['Changed dimensions >= 4'])==int((i,j)in changed)
        w=j; suffix=[]
        while w in parent:
            suffix.append(f' --{ops[w]}--> {w}')
            w=parent[w]
        assert w==a and int(r['Number of steps'])==len(suffix)
        assert r['Path']==str(w)+''.join(reversed(suffix))
    assert seen==kept
    print('Verified the 4874 per-entry counts and all 20001 paths and matrices.')

def verify_paths(S,T):
    parent={}; opcount=Counter(); origins={}
    for r in rows(root/'edges.csv'):
        a,b,k,i,j=(int(r[c])for c in ('parent','child','root','first','second'))
        assert b not in parent and r['reverse'] in ('true','false')
        parent[b]=a
        origins[b]=k
        if r['reverse']=='true':a,b=b,a
        opcount[r['kind']]+=1
        assert canonical(step(T[a],r['kind'],i,j))==canonical(T[b])
    assert opcount==dict(alpha=8942,kappa=555,zeta=275)
    def top(j):
        visited=set()
        while j in parent:
            assert j not in visited
            visited.add(j)
            j=parent[j]
        return j
    assert all(top(b)==k for b,k in origins.items())
    label={}
    for j,C in T.items():
        ca=canonical(C)
        assert ca not in label
        label[ca]=j
        # The coefficient of every column product with the cube of
        # the ambient sum tests nonemptiness before applying Bertini.
        t,_,_=invariants(*C)
        assert sum(t.values())>0
    start={i:label[canonical(C)]for i,C in S.items()}
    assert set(start.values())==T.keys()-parent.keys()
    assert len(set(start.values()))==4615
    print('Distinct starting matrices',len(set(start.values())), 'targets',len(T),'tree edges',len(parent),dict(opcount))
    forest=defaultdict(set)
    for j in T:forest[top(j)].add(j)
    kept={(i,j) for i,r in start.items()for j in forest[r]}
    raw={};excluded=set();different=set()
    for r in rows(root/'pairs.csv'):
        i,a,j,k=(int(r[c])for c in ('entry','start_label','target_label','normal_root_label'))
        assert (i,j)not in raw and a==start[i] and k==top(j)
        raw[i,j]=a
        if a==k:
            assert (i,j)in kept and r['result']=='kept'
        else:
            assert r['result']=='excluded' and (i,j)not in kept
            different.add(tuple(sorted((a,k))))
            excluded.add((i,j))
    assert set(raw)==kept|excluded and len(raw)==23608
    assert len(excluded)==3607 and len(kept)==20001 and len(different)==102
    def stamp(key):
        d,Q=T[key]
        return sum(sum(n*v+12*v*v for n,v in zip(d,q))**3 for q in Q)
    for a,b in different: assert canonical(T[a])!=canonical(T[b]) and stamp(a)!=stamp(b)
    assert {j for _,j in kept}==set(T)
    changed={(i,j) for i,j in kept if high(S[i])!=high(T[j])}
    assert len(changed)==8574 and len({i for i,_ in changed})==494
    print('Candidate pairs',len(raw),'excluded',len(excluded),'kept',len(kept),'distinct pairs of roots',len(different))
    print('Changed multiset of dimensions >= 4:',len(changed),'pairs,',len({i for i,j in changed}),'entries.')
    assert (7886,94165)in changed and parent[94165]==start[7886]==95361
    assert S[7886]==pack((1,5),[(1,1),(1,1),(0,4)])
    assert canonical(T[94165])==canonical(pack((1,4),[(2,1),(0,4)]))
    assert (7447,17438)in excluded and (7487,17438)in kept
    def destinations(table,num):
        return {j for i,j in table if i==num}
    x,y=destinations(kept,7447),destinations(kept,7487)
    assert (len(x),len(y))==(45,270) and x.isdisjoint(y)
    assert destinations(raw,7447)==destinations(raw,7487)==x|y
    print('Entries 7447 and 7487 have the same 315 numerical candidates and disjoint reachable sets of 45 and 270.')
    verify_tables(S,T,start,parent,kept,excluded,changed)
    return set(raw)

def write_matrix(C,f):
    d,Q=C
    assert len(d)<=15 and max(d)<10 and max(map(max,Q))<10
    t,c,e=invariants(d,Q)
    fmt=lambda a:''.join(map(str,a))
    print(e,*c,'|',fmt(d),*map(fmt,Q),file=f)
    return e,c

def enumerate_all(S,T,dest):
    a,b,c=map(all_count,(2,4,6))
    v=b-comb(a+1,2)
    w=c-a*v-comb(a+2,3)
    assert w==95443
    print('Burnside totals',a,b,c,'connected',a,v,w,flush=True)
    sr,ta=Counter(),Counter()
    with (dest/'src_shape.tmp').open('w')as f:
        for A in S.values():
            e,c=write_matrix(A,f)
            sr[e]+=1
            assert min(c)>=24 and max(c)<=64
    have=set()
    with (dest/'all_shape.tmp').open('w')as f:
        for j,C in enumerate(generate(),1):
            d,Q=C
            assert all(sum(q)>2 or any(r>1 and x for r,x in zip(d,q))for q in Q)
            mask={0}
            for k in d:
                for q in Q:
                    u={i for i,x in enumerate(q) if x}
                    if mask&u:mask.update(u)
            assert len(mask)==len(d)
            # Distinct hashes imply distinct canonically reordered matrices.
            key=hashlib.sha256(repr(canonical(C)).encode()).digest()
            assert key not in have
            have.add(key)
            if j in T:assert C==T[j]
            e,c=write_matrix(C,f)
            if e in sr:
                assert min(c)>=24 and max(c)<=64
                ta[e]+=1
    assert len(have)==w and max(T)<=w and set(sr)==set(ta) and len(sr)==65
    assert sum(ta.values())==68405 and sum(sr[k]*ta[k] for k in sr)==13358105
    print('Distinct reduced candidates',len(have),'targets in Euler ranges',sum(ta.values()),flush=True)

def full(S,T,raw):
    with tempfile.TemporaryDirectory()as tmp:
        dest=Path(tmp)
        enumerate_all(S,T,dest)
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-ftrapv',str(root/'scan.cpp'),'-o','scan'],cwd=dest,check=True)
        with (dest/'hits').open('w')as out:
            subprocess.run(['./scan'],cwd=dest,check=True,stdout=out)
        observed=set()
        ids=[None,*S]
        for line in (dest/'hits').open():
            i,j,*w=line.split()
            i,j=ids[int(i)],int(j)
            assert (i,j) in raw and (i,j) not in observed
            observed.add((i,j))
            assert len(w)==len(T[j][0])
        assert observed==raw
        print('All pairs from the numerical search agree with the supplied table.')

def verify_big_rows(S,T,raw):
    # Only use the matrices and the raw list of pairs, before edge or root tests.
    def data(C):
        t,c,e=invariants(*C)
        big=[i for i in range(len(c)) if t[i,i,i]>0]
        return len(big),sum(c[i] for i in big)
    start={i:data(C) for i,C in S.items()}
    goal={j:data(C) for j,C in T.items()}
    counts=Counter()
    seen=set()
    for r in rows(root/'big_rows.csv'):
        i,j,m,n,u,v=map(int,r.values())
        assert (i,j) in raw and (i,j) not in seen
        seen.add((i,j))
        assert start[i]==(m,u) and goal[j]==(n,v)
        assert (m,u)==(n,v)
        counts[m]+=1
    assert seen==raw and {j for i,j in raw}==set(T)
    assert counts=={0:7061,1:15152,2:1385,3:10}
    def repeated(C):
        d,q=C
        lines=[row for n,row in zip(d,zip(*q)) if n==1]
        return len(lines)!=len(set(lines))
    duplicates=sum(map(repeated,S.values()))
    assert duplicates==261
    print('Big-row counts and c2 totals agree on all',len(raw),'numerical pairs.')
    print('Pairs by big-row count',sorted(counts.items()))
    print('Starting entries with identical P1 rows',duplicates,'without',len(S)-duplicates,flush=True)

if __name__=='__main__':
    S=matrices(root.parents[2]/'data/chosen_configurations/01_direct_class_4874.csv','Num','Chosen configuration matrix')
    T=matrices(root/'targets.csv','Matrix','Configuration matrix')
    assert (len(S),len(T))==(4874,14387)
    raw={(int(r['entry']),int(r['target_label'])) for r in rows(root/'pairs.csv')}
    assert len(raw)==23608
    if sys.argv[1:]==[]:
        full(S,T,raw)
    elif sys.argv[1:] not in (['--paths'],['--big-rows']):
        raise SystemExit('Use check.py, check.py --paths or check.py --big-rows')
    verify_big_rows(S,T,raw)
    if sys.argv[1:]!=['--big-rows']:
        assert verify_paths(S,T)==raw
