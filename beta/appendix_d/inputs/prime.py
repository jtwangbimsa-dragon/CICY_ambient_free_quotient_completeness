"""Prime-order reduction on exactly the 172 additional working matrices."""
from e1test import candidates
from screen import divs, makeform
from symset import build, make
from pretest import setup, rows, vertical
from chow import coefficient
from stable_map_euler import stable_map_euler_number
from collections import Counter
from pathlib import Path
from itertools import product
from math import isqrt
import numpy as np
import csv, json

def vertical_number(d,q,i):
    # Coefficient of x^n y^(n-1) in (x-y) times the top Chern polynomial.
    rest = d[:i]+d[i+1:]
    forms = [(a,c[i]-a)+c[:i]+c[i+1:] for c in q for a in range(c[i]+1)]
    n=d[i]
    p=coefficient((n,n-1)+rest,forms)
    return p[(1,0)+(0,)*len(rest)]-p[(0,1)+(0,)*len(rest)]

def prime(x):
    return x>1 and all(x%t for t in range(2,isqrt(x)+1))

def permutations(G):
    # The stabilizer chain stores one transversal for each orbit at each level.
    I=tuple(range(len(G['pool'])))
    pos=0
    levels=[]
    for i,orbit in G['chain']:
        nxt=pos+len(orbit)-1
        options=[I]+G['gens'][pos:nxt]
        assert [h[G['base'][i]] for h in options]==orbit
        pos=nxt
        if len(options)>1:levels.append(options)
    assert pos==len(G['gens'])
    for ops in product(*levels):
        g=I
        for h in ops:g=tuple(g[j] for j in h)
        yield g

def prime_order(s):
    # Cycles must have a single common prime length, apart from fixed points.
    p=1
    done=0
    for i,j in enumerate(s):
        if i==j or done>>i&1:continue
        k=i;l=0
        while not done>>k&1:
            l+=1;done|=1<<k;k=s[k]
        assert i==k
        if p==1:
            if not prime(l): return 0
            p=l
        if l!=p:return 0
    return p

def check():
    data=list(rows('open.jsonl'))
    assert len(data)==len({x['Num'] for x in data})==172
    out=Path('results');(out/'groups').mkdir(parents=True,exist_ok=True)
    supports=json.loads(Path("supports.json").read_text())
    grouped=Counter();total=Counter()
    with (out/'screens.jsonl').open('w') as w, (out/'lattice.csv').open('w') as f:
        table=csv.writer(f)
        table.writerow(['Num','E1 route','Cubic isometries','Prime-order elements','Surviving involutions','Stable-map witnesses'])
        for x in data:
            n=x['Num'];d,q,T,c,e=setup(x)
            H=[vertical_number(d,q,i) for i in range(len(d))]
            assert all(v>=0 and v==vertical(d,q,T,i) for i,v in enumerate(H))
            ix,left=candidates(x,H,[])
            method='unit' if ix==1 else 'RR' if not left else 'curve'
            grouped[method]+=1
            witnesses=[]
            if left:
                for S in supports[str(n)]:
                    mask=[int(i in S) for i in range(len(d))]
                    val,graphs=stable_map_euler_number(x['rows'],mask)
                    assert val and sum(mask) in (2,3)
                    witnesses.append((mask,str(val)))
                assert all(any(sum(a*b for a,b in zip(v,beta))%p for beta,val in witnesses) for p,v in left)
            G=build(x,make(x))
            assert G is not None
            (out/'groups'/f'{n}.json').write_text(json.dumps(G,separators=(',',':'))+'\n')
            T,c,e=makeform(x)
            assert divs(T,c,e,np.eye(len(d),dtype='int64'))[0]==1
            passed=0;seen=0;tests=0
            for s in permutations(G):
                seen+=1
                o=prime_order(s)
                if o<2:continue
                tests+=1
                if e//2%o:continue
                A=np.array([G['pool'][s[i]] for i in G['base']],dtype='int64').T
                assert np.array_equal(A.T@c,c)
                assert np.array_equal((A.T@np.einsum('ijk,ia->ajk',T,A))@A,T)
                g=divs(T,c,e,A)[0]
                if g%o:continue
                assert o==2
                passed+=1
                print(json.dumps([n,passed,1,o,g,[o],s],separators=(',',':')),file=w)
            assert seen==G['order'] and passed
            total.update(matrices=seen,prime_orders=tests,passed=passed,stable_maps=len(witnesses))
            table.writerow([n,method,seen,tests,passed,json.dumps(witnesses)])
    assert grouped=={'unit':117,'RR':44,'curve':11} and total['matrices']==513512 and total['passed']==4082
    print('E1:',grouped,'Lattice enumeration:',total)
if __name__=='__main__':check()
