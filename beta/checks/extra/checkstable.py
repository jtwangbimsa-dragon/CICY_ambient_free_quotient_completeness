"""Independent audit of all 18 App D localization values. For two or three active
rows enumerate central vertices and middle edges instead of Prüfer strings.
Specialize with a different set of integral weights and reduce modulo 1,000,000,007.
"""
import csv,json,itertools,math
from pathlib import Path
out=Path(__file__).resolve().parent
d=out/'picard'
F=1000000007
assert __debug__ and all(F%p for p in range(2,math.isqrt(F)+1))
xs={r['Num']:r for r in map(json.loads,(d/'open.jsonl').open())}
def test(k,S):
    n=xs[k]['dim'];Q=list(zip(*xs[k]['rows']))
    a=[i for i,t in enumerate(S) if t]
    assert len(a) in (2,3)
    count=0;res=0
    # Weight of O(1) at the chosen fixed point on each row.
    W=[[(i+1)**2*17+(x+1)*pow(31,i,F) for x in range(v+1)] for i,v in enumerate(n)]
    e=[{x:math.prod(x-y for y in wi if x!=y)%F for x in wi} for wi in W]
    def value(x,trans,m):
        # m is the middle edge, or None for the star. Its left and right leaves
        # are uniquely assigned by ordering their factor colours.
        nodes=[x];edges=[]
        for i in ([m]+[r for r in a if r!=m] if m is not None else a):
            j=1 if m is not None and len(edges)==2 else 0
            nodes.append(nodes[j][:i]+(trans[i],)+nodes[j][i+1:])
            edges.append((j,len(nodes)-1,i))
        den=math.prod(e[i][z] for i,z in enumerate(x))*math.prod(e[i][z] for i,z in trans.items())
        num=1;flags=[[] for t in nodes]
        for j,l,i in edges:
            v=nodes[j][i]-nodes[l][i]
            flags[j].append(v);flags[l].append(-v)
        for z in flags:
            if len(z)==1:num*=z[0]
            elif len(z)==2:den*=sum(z)
            else:den*=math.prod(z)
        for q in Q:
            h=sum(z*b for z,b in zip(x,q))
            num=num*h%F
            heights=[h]
            for j,l,i in edges:
                step=trans[i]-x[i]
                h=heights[j]
                heights.append(h+step*q[i])
                for t in range(1,q[i]+1):num=num*(h+t*step)%F
        return num*pow(den,-1,F)%F
    for x in itertools.product(*W):
        for y in itertools.product(*([t for t in W[i] if t!=x[i]] for i in a)):
            for m in ([None]+a if len(a)==3 else [None]):
                count+=1;res=(res+value(x,dict(zip(a,y)),m))%F
    return count,res
num=0
for r in csv.DictReader((d/'results/lattice.csv').open()):
    k=int(r['Num'])
    for S,v in json.loads(r['Stable-map witnesses']):
        count,z=test(k,S)
        assert z==int(v)%F and z
        print(k,S,count,z,flush=True);num+=1
assert num==18
print('PASS',num)
