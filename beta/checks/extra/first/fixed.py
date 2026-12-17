"""C2 obstructions on smooth members of the specified working presentation."""
from pathlib import Path
import json,csv,math,itertools,collections
src=Path(__file__).resolve().parent.parent/'picard'
def rows(path):
 with open(path) as f:
  for line in f:yield json.loads(line)
xs={x['Num']:x for x in rows(src/'open.jsonl')}
ids=set(xs)
classes=collections.defaultdict(list)
for n,i,s,o,g,opt,P in rows(src/'results/screens.jsonl'):
 if n in ids and 2 in opt:
  assert o==2
  classes[n].append((i,s,P))
assert len(ids)==172

from functools import lru_cache
from itertools import product
from math import comb
from collections import Counter,deque
def hall(q,d):
 slots=[i for i,k in enumerate(d) for _ in range(k)]
 used=[None]*len(slots)
 def go(a,vis):
  for j,i in enumerate(slots):
   if a[i] and j not in vis:
    vis.add(j)
    if used[j] is None or go(used[j],vis):
     used[j]=a;return True
  return False
 return all(go(a,set()) for a in q)
@lru_cache(None)
def bound(d,q,t):
 # rows with target 0 force all columns they touch in/out together
 parts=[{j} for j in range(len(q))]
 for i,n in enumerate(d):
  if t[i]:continue
  adj={j for j,c in enumerate(q) if c[i]}
  joined=set().union(*(a for a in parts if a&adj))
  parts=[a for a in parts if not a&adj]+[joined]
 total=0
 for h in product((0,1),repeat=len(parts)):
  S=set().union(*(a for a,k in zip(parts,h) if k))
  if not S:continue
  dim=1;z=0
  for i,n in enumerate(d):
   v=t[i]-sum(q[j][i] for j in S)
   if v>=0:dim*=comb(v+n,n)
   elif v<=-n-1:dim*=comb(-v-1,n);z+=n
   else:break
  else:
   if z==len(S)-1:total+=dim
 return total
@lru_cache(None)
def chars(e,Q,P):
 R=range(len(e))
 W=[i for i in R if P[i]==i]
 pairs=[];fixed=[];constant=[]
 for a,m in Counter(Q).items():
  b=tuple(a[k] for k in P)
  if a>b:continue
  c=tuple(a[i]+(a[P[i]] if P[i]!=i else 0) for i in R)
  if a!=b:
   if bound(e,Q,a)!=m or bound(e,Q,b)!=m:
    def good(a):
     return any(b!=a and Q.count(b)==1 and all(u<=v for u,v in zip(b,a)) and 
      bound(e,Q,a)==m+math.prod(comb(n+v-u,n) for n,u,v in zip(e,b,a)) for b in Q)
    if not good(a) or not good(b):return 'koszul' 
   pairs.extend([c]*m)
  elif bound(e,Q,a)==m and any(a[i]%2 for i in W):
   fixed.append((c,m))
  else:constant.extend([c]*m)
 for t in product(*(range(1+(e[i]+1)//2) for i in W)):
  comp=[]
  for values in product(*(range(1+(k!=0)) for k in t)):
   d=[e[i] if i<P[i] else 0 for i in R]
   for i,k,v in zip(W,t,values):d[i]=k-1 if v else e[i]-k
   neg=[sum(a[i]*v for i,v in zip(W,values))%2 for a,m in fixed]
   comp.append((d,neg))
  for u in product(*(range(m+1) for a,m in fixed)):
   for d,neg in comp:
    equations=pairs+constant
    for (a,m),k,l in zip(fixed,u,neg):equations+=[a]*(k if l else m-k)
    if hall(equations,d):break
   else:return 'hall'
 return 'excluded_chars'


@lru_cache(None)
def multi(n,drop):
 d=xs[n]['dim'];q=list(zip(*xs[n]['rows']));I=range(len(d))
 J=[i for i in I if i not in drop];e=tuple(d[i] for i in J)
 groups=[{j} for j in drop]
 for a in q:
  V={j for j in drop if a[j]}
  if not V:continue
  if any(a[j]!=1 for j in V):return None
  groups=[r for r in groups if not r&V]+[set().union(*(r for r in groups if r&V))]
 Q=[tuple(a[i] for i in J) for a in q if all(not a[i] for i in drop)]
 for V in groups:
  cols=[a for a in q if any(a[j] for j in V)]
  if len(V)>1:
   ls=sorted(d[i] for i in V)
   if ls not in ([1,2],[1,1,2],[1,2,2]):return None
   shared=[a for a in cols if sum(a[j] for j in V)>1]
   if len(shared)!=len(V)-1 or any(sum(a)!=2 or sorted(d[j] for j in V if a[j])!=[1,2] for a in shared):return None
  Q.append(tuple(sum(a[i] for a in cols) for i in J))
 Q=tuple(sorted(Q))
 assert sum(e)-len(Q)==3 and all(sum(r)==n0+1 for r,n0 in zip(zip(*Q),e))
 if not hall(Q,e):return None
 return e,Q,tuple(tuple(sorted(V)) for V in groups)

def attempt(n,cols):
 I=range(len(cols));p={i:v.index(1) for i,v in enumerate(cols) if sum(map(abs,v))==1 and max(v)==1}
 drop=tuple(i for i in I if i not in p)
 J=list(p)
 assert not any(p.get(p[i])!=i or xs[n]['dim'][i]!=xs[n]['dim'][p[i]] for i in J)
 extra=[{i,p[i]} for i in J if i<=p[i] and xs[n]['dim'][i]==1]
 if multi(n,drop)==None:return 'adjacent', None
 reasons=[]
 for s in range(len(extra)+1):
  for sets in itertools.combinations(extra,s):
   D=tuple(sorted(set(drop).union(*sets)));K=[i for i in I if i not in D]
   A=multi(n,D)
   if not A:continue
   e,Q,groups=A
   P=tuple(K.index(p[i]) for i in K)
   if sorted(tuple(a[k] for k in P) for a in Q)!=list(Q):
    reasons.append('permutation');continue
   outcome=chars(e,Q,P)
   if outcome=='excluded_chars':
    kind='paired' if any(len(v)>1 for v in groups) else 'direct' if not D else 'simple'
    return kind,dict(D=D,blocks=groups,perm=P,dims=e,columns=Q)
   reasons.append(outcome)
 return '+'.join(sorted(set(reasons))),None

def run():
 from resource import getrusage,RUSAGE_SELF
 rows_in={x["Num"]:x for x in rows(src/"working_172.jsonl")}
 e3={x["Num"]:x for x in rows(src/"results/e3.jsonl")}
 totals=Counter();counts=Counter()
 with open("certificates.jsonl","w") as out,open("summary.csv","w",encoding="utf-8-sig") as sf:
  table=csv.writer(sf)
  table.writerow(["编号","优先64","候选商Hodge数","对合矩阵总数","原行置换直接排除","独立消元排除","相邻行消元排除","余下矩阵数","固定构型所有光滑成员"])
  for n in sorted(ids):
   g=json.load(open(src/f'results/groups/{n}.json'));hist=Counter();N=0;seen=set();prof=set()
   assert rows_in[n]["working_conf"]==xs[n]["rows"]
   assert e3[n]["E3_certified"] and e3[n]["canonical_hash_working"]==rows_in[n]["canonical_hash_working"]
   for i,s,P in classes[n]:
    k=0
    for a in (tuple(P),):
     assert a not in seen and all(a[v]==j for j,v in enumerate(a))
     seen.add(a)
     M=[g['pool'][a[b]] for b in g['base']]
     h=(len(M)+sum(row[j] for j,row in enumerate(M)))//2
     prof.add((h,h-xs[n]['Euler']//4))
     ans,cert=attempt(n,M)
     hist[ans]+=1;k+=1;N+=1
     print(json.dumps(dict(Num=n,screen_class=i,pool_permutation=a,status=ans,proof=cert),separators=(',',':')),file=out)
    assert s==k
   assert N>0 and N==len(classes[n])

   miss=N-hist['direct']-hist['simple']-hist['paired']
   table.writerow([n,("是" if len(prof)==1 else "否")," | ".join(map(str,sorted(prof))),N,hist['direct'],hist['simple'],hist['paired'],miss,'尚未排尽' if miss else '排除自由对合'])
   counts[("是" if len(prof)==1 else "否"),miss==0]+=1
   totals.update(hist)
 print(totals,counts,getrusage(RUSAGE_SELF).ru_maxrss)
if __name__=='__main__':run()
