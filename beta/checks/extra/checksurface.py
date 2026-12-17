"""Trace and residual intersection audit using only serialized arithmetic inputs."""
from pathlib import Path
from itertools import product
from math import comb,prod
import json,collections,functools
d=Path(__file__).resolve().parent
def records(p):return map(json.loads,(d/p).open())
X={x['Num']:x for x in records('picard/open.jsonl')}
S={s['Num']:s for s in records('second/surfaces.jsonl')}
A={(i,tuple(p)) for i,a,b,c,e,l,p in records('picard/results/screens.jsonl')}
B={(a['Num'],tuple(a['pool_permutation'])):bool(a['proof']) for a in records('first/certificates.jsonl')}
assert __debug__ and len(A)==4082 and set(B)==A and sum(B.values())==2567
A={a for a in A if not B[a]}
@functools.lru_cache(None)
def group(k):return json.loads((d/f'picard/results/groups/{k}.json').read_bytes())
def bound(e,Q,a):
 z=0
 for h in product((0,1),repeat=len(Q)):
  diff=[x-sum(t*u for t,u in zip(col,h)) for col,x in zip(zip(*Q),a)]
  if any(-n<=j<0 for n,j in zip(e,diff)):continue
  if sum(n for n,j in zip(e,diff) if j<0)!=sum(h)-1:continue
  z+=prod(comb(j+n,n) if j>=0 else comb(-j-1,n) for n,j in zip(e,diff))
 return z
def top(e,Q):
 assert sum(e)==len(Q)
 return sum(prod(q[i] for q,i in zip(Q,y)) for y in product(*(tuple(i for i,v in enumerate(q) if v and e[i]) for q in Q)) if [y.count(i) for i in range(len(e))]==e)
cc=collections.Counter()
for a in records('second/matrices.jsonl'):
 k=a['Num'];p=a['P'];A.remove((k,tuple(p)))
 g=group(k);M=[g['pool'][p[j]] for j in g['base']]
 n=X[k]['dim'];R=S[k]['surface_rows'];U=S[k]['pencils']
 assert all(not M[i][j] for i in R for j in range(len(n)) if j not in R)
 tr=sum(M[i][i] for i in R);assert tr==a['trace'] and tr in (-2,0,2)
 if tr!=2:
  cc[tr]+=1;continue
 F=a['fixed_point'];J=F['kept_rows'];D=F['removed'];e=[n[j] for j in J]
 P=F['permutation'];assert all(M[i]==[int(j==J[P[h]]) for j in range(len(n))] for h,i in enumerate(J))
 assert all(P[J.index(i)]==J.index(i) for i in U)
 T=[q for j,q in enumerate(zip(*X[k]['rows'])) if j not in S[k]['columns']]
 assert all(sum(t[i] for i in D)<=1 for t in T)
 for i in D:
  L=[t for t in T if t[i]];assert len(L)==n[i]+1
  T=[t for t in T if not t[i]]+[list(map(sum,zip(*L)))]
 Q=sorted([t[i] for i in J] for t in T);assert Q==F['columns'] and all(Q.count(q)==1 for q in Q)
 C=[Q.index([q[i] for i in P]) for q in Q]
 assert all(C[C[j]]==j for j in C)
 K=[j for j in C if j<=C[j]]
 H=[bound(e,Q,y) for y in Q];assert H==F['bounds'] and all(H[j]==1 for j in C if j!=C[j])
 u=F['killed'];s=F['selected_pencil'];assert J[s] in U and u in K and C[u]==u and Q[u][s]==1
 assert all(i==s or i!=P[i] or not Q[u][i]%2 for i in P)
 if H[u]!=1:
  v=F['lower'];assert v in K and C[v]==v and H[v]==1 and H[u]==3 and all(Q[u][i]-Q[v][i]==int(i==s) for i in P)
 K.remove(u);pos=[i for i in P if i<=P[i]]
 caps=[e[i] if P[i]!=i else e[i]//2 for i in pos]
 z=top(caps,[[Q[j][i]+(Q[j][P[i]] if P[i]!=i else 0) for i in pos] for j in K]);assert z in (2,4)
 cc[tr,z,H[u]]+=1
assert len(S)==47 and not A
print('All 4082 records linked. Of the 1515 surface matrices, counts by trace or (trace, intersection, b(u))',cc)
