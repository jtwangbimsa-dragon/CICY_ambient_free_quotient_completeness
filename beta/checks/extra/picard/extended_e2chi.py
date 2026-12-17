"""Full finite E2-chi screen using the stabilizer chain verifier of Appendix D.
All finite orders, without a matrix cap. Call in a copy of checks/extra/picard.
"""
from pathlib import Path
import json,csv,math
import numpy as np
from symset import build,make
from prime import permutations
from screen import divs,makeform
from chow import invariants
from collections import Counter
if not __debug__: raise SystemExit('Assertions required')
def order(s):
    unused=set(s);k=1
    while unused:
        a=min(unused);i=a;d=0
        while i in unused:
            unused.remove(i);d+=1;i=s[i]
        assert i==a
        k=math.lcm(k,d)
    return k

def one(x):
    T,C,e=makeform(x)
    V=make(x)
    G=build(x,V)
    assert G is not None, x['Num']
    b=set(G['base'])
    Mpool=np.array(G['pool'],dtype=np.int64)
    s=Counter()
    for h in permutations(G):
        s['count']+=1
        if all(h[i] in b for i in b):s['perm']+=1;continue
        k=order(h)
        if (e//2)%k:s['euler']+=1;continue
        M=Mpool[[h[i] for i in G['base']]].T
        g,_,_=divs(T,C,e,M)
        assert g%k,(x['Num'],k,g,h)
        s['rest']+=1
    assert s['count']==G['order']
    return dict(Num=x['Num'],stage='complete',**s)

def main():
    src=Path(__file__).resolve().parents[2]/'02_extended_class_2635.csv'
    rows=[]
    for r in csv.DictReader(src.open()):
        n=tuple(json.loads(r['Ambient dimensions']))
        a=json.loads(r['Chosen configuration matrix'])
        T,C,e=invariants(n,tuple(zip(*a)))
        rows.append(dict(Num=int(r['Num']),dim=n,rows=a,Euler=e))
    rows.sort(key=lambda x:(x['Num'] not in (3936,4081), -len(x['dim']),x['Num']))
    assert len(rows)==len({x['Num'] for x in rows})==2635
    counts=Counter()
    target=Path(__file__).with_name('e2screen.jsonl')
    tmp=target.with_suffix('.tmp')
    with tmp.open('w')as out:
        for i,x in enumerate(rows):
            y=one(x)
            assert y['count']==sum(y.get(k,0) for k in ('perm','euler','rest'))
            counts.update({k:y.get(k,0) for k in ('count','perm','euler','rest')})
            print(json.dumps(y),file=out,flush=True)
            if (i+1)%500==0:print('Processed',i+1)
    assert dict(counts)=={'count':1929082,'perm':6902,'euler':1179594,'rest':742586},counts
    tmp.replace(target)
    print('PASS',len(rows),dict(counts))
if __name__=='__main__':main()
