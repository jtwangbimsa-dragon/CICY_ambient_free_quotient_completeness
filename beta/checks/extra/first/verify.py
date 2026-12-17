"""Recheck the 2,567 successful records with a separate transform and Chern test."""
import fixed as f
from itertools import product
from math import comb,prod
from collections import Counter
from functools import lru_cache
import csv,json
@lru_cache(None)
def independent_bound(e,Q,t):
 # Walk the full binary subset tree, cutting dead intervals using the Bott gap.
 rem=list(map(sum,zip(*Q)))
 def walk(k,size,v):
  if any(-n<=h<0 and h-r>=-n for h,r,n in zip(v,rem,e)):return 0
  if k==len(Q):
   if size!=1+sum(n for n,h in zip(e,v) if h<0):return 0
   return prod(comb(h+n,n) if h>=0 else comb(-h-1,n) for h,n in zip(v,e))
  a=Q[k]
  for j,tj in enumerate(a):rem[j]-=tj
  x=walk(k+1,size,v)+walk(k+1,size+1,tuple(a-b for a,b in zip(v,a)))
  for j,tj in enumerate(a):rem[j]+=tj
  return x
 return walk(0,0,t)
@lru_cache(None)
def chow(e,q):
 # Multiply linear forms, retaining the support. No matching algorithm.
 support={e}
 for a in q:
  support={d[:j]+(d[j]-1,)+d[j+1:] for d in support for j,v in enumerate(a) if v and d[j]}
  if not support:return False
 return True
def verify():
 seen=set();h=Counter();traces={}
 for c in map(json.loads,open('certificates.jsonl')):
  n=c['Num'];k=c['proof'];h[c['status']]+=1
  if not k:continue
  q=list(zip(*f.xs[n]['rows']));d=f.xs[n]['dim'];R=list(range(len(d)))
  for V in k['blocks']:
   for i in sorted(V,key=lambda i:sum(int(a[i] and a[j]) for a in q for j in V if j!=i)):
    a=[x for x in q if x[i]]
    assert len(a)==d[i]+1 and all(x[i]==1 for x in a)
    q=[x for x in q if not x[i]]+[tuple(0 if j==i else sum(x[j] for x in a) for j in R)]
  Q=tuple(sorted(tuple(x[j] for j in R if j not in k['D']) for x in q));e=tuple(k['dims']);P=tuple(k['perm'])
  assert Q==tuple(map(tuple,k['columns']))
  if (e,Q,P) in seen:continue
  seen.add((e,Q,P))
  for a in set(Q):assert independent_bound(e,Q,a)==f.bound(e,Q,a)
  assert f.chars(e,Q,P)=='excluded_chars'
 assert sum(h.values())==4082
 print(h,len(seen),independent_bound.cache_info(),chow.cache_info())
if __name__=='__main__':
 f.hall=lambda q,d:chow(tuple(d),tuple(q))
 verify()
