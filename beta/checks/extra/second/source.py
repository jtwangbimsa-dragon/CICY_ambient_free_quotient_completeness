from pathlib import Path
import sys
old=Path(__file__).resolve().parent.parent/'first'
sys.path.insert(0,str(old))
from fixed import *
def entries(show_all=False):
 for a in rows(old/'certificates.jsonl'):
  n=a['Num']
  if a['proof'] and not show_all:continue
  g=loadgroup(n);M=[g['pool'][a['pool_permutation'][i]] for i in g['base']]
  drop=tuple(i for i,v in enumerate(M) if min(v)<0)
  q=list(zip(*xs[n]['rows']));d=xs[n]['dim']
  groups=[{j} for j in drop]
  for c in q:
   I={j for j in drop if c[j]}
   if not I:continue
   groups=[s for s in groups if not s&I]+[set().union(*(s for s in groups if s&I))]
  yield n,a,M,d,q,tuple(sorted(tuple(sorted(V)) for V in groups))
@lru_cache(None)
def loadgroup(n):return json.load(open(src/f'results/groups/{n}.json'))
