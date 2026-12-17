"""Second pass for the 1,515 matrices in the first round. All indices zero based."""
from source import *
from resource import getrusage,RUSAGE_SELF

def rings():
 Ss={}
 for n,a,M,d,q,groups in entries():
  V=next((v for v in groups if len(v)==4 and sum(sum(c[i] for i in v)>1 for c in q)==4),None)
  if V is None:continue
  B=sorted(set(j for c in q if any(c[i] for i in V) for j,k in enumerate(c) if k and j not in V));R=sorted(set(V)|set(B))
  assert n not in Ss or Ss[n]==(V,B,R)
  Ss[n]=(V,B,R)
 return Ss


def gram(d,q,R,L):
 # Product of divisors on the six-factor ambient surface. Compute all pairings.
 dim=tuple(d[j] for j in R)
 poly={dim:1}
 for a in L:
  nxt=Counter()
  for rem,k in poly.items():
   for i,j in enumerate(R):
    if rem[i] and a[j]:nxt[rem[:i]+(rem[i]-1,)+rem[i+1:]]+=k*a[j]
  poly=nxt
 return [[poly[tuple(int(k==i)+int(k==j) for k in range(6))] for j in range(6)] for i in range(6)]

@lru_cache(None)
def surface(n,V,U,R):
 d=xs[n]['dim'];q=list(zip(*xs[n]['rows']));I=range(len(d))
 assert len(R)==6 and len(U)==2 and len(V)==4
 assert sorted(d[j] for j in V)==[1,1,2,2] and [d[j] for j in U]==[1,1]
 L=[a for a in q if any(a[j] for j in V)]
 T=[a for a in q if a not in L]
 A=[j for j in I if j not in R]
 edges={tuple(i for i in I if a[i]) for a in L}
 assert len(L)==len(edges)==6
 assert all(sum(a)==2 for a in L)
 assert all(i in R and j in R and sorted((d[i],d[j]))==[1,2] for i,j in edges)
 assert all(sum(i in edge for edge in edges)==(1 if i in U else d[i]+1) for i in R)
 assert all(sum(i in edge and any(j in U for j in edge) for edge in edges)==1 for i in R if d[i]==2)
 assert all(sum(c[i] for c in T)==(d[i]+1 if i in A else int(i in U)) for i in I)
 assert sum(d[j] for j in A)==len(T)+1
 assert hall(T,[d[j] if j in A else 0 for j in I])
 comp=[{j} for j in A]
 for a in T:
  touched={j for j in A if a[j]};assert touched
  comp=[v for v in comp if not v&touched]+[set().union(*(v for v in comp if v&touched))]
 assert len(comp)==1
 G=gram(d,q,R,L)
 assert G[R.index(U[0])][R.index(U[1])]==2
 def det(M):
  if not M:return 1
  return sum(((-1)**j)*v*det([r[:j]+r[j+1:] for r in M[1:]]) for j,v in enumerate(M[0]) if v)
 assert abs(det(G))==1
 return dict(Num=n,ring=V,pencils=U,surface_rows=R,columns=[i for i,c in enumerate(q) if c in L],gram=G,det=det(G))

@lru_cache(None)
def koszul(e,Q,a):
 # Independent full subset traversal. The two pencil rows have row sum one.
 z=0
 for h in product((0,1),repeat=len(Q)):
  if not any(h):continue
  u=[x-sum(c[i]*b for c,b in zip(Q,h)) for i,x in enumerate(a)]
  if any(-n<=j<0 for j,n in zip(u,e)):continue
  if sum(n for j,n in zip(u,e) if j<0)!=sum(h)-1:continue
  z+=math.prod(comb(n+j,n) if j>=0 else comb(-j-1,n) for j,n in zip(u,e))
 return z

def residual(M,d,q,V,U,R):
 assert all(M[i][i]==1 and sum(map(abs,M[i]))==1 for i in U)
 out=[i for i in range(len(d)) if i not in V]
 T=[c for c in q if not any(c[j] for j in V)]
 # The auxiliary P1 between the swapped planes can also be contracted.
 D0=[i for i in out if min(M[i])<0]
 extra=[i for i in out if i not in D0 and i not in U and d[i]==1 and M[i][i]==1]
 for optional in [[],*([i] for i in extra)]:
  D=sorted(D0+optional);J=[j for j in out if j not in D]
  if any(sum(c[i] for i in D)>1 for c in T):continue
  P=tuple(J.index(M[i].index(1)) for i in J)
  B=[J.index(i) for i in U]
  assert all(sum(map(abs,M[i]))==1 for i in J)
  assert all(P[P[j]]==j and d[J[P[j]]]==d[J[j]] for j in range(len(J)))
  e=tuple(d[i] for i in J);Q=[tuple(c[i] for i in J) for c in T if not any(c[j] for j in D)]
  for j in D:Q.append(tuple(sum(c[i] for c in T if c[j]) for i in J))
  Q=tuple(sorted(Q))
  assert sorted(tuple(c[k] for k in P) for c in Q)==list(Q)
  assert sum(e)==len(Q)+3
  caps=tuple(e[i] if P[i]>i else e[i]//2 if P[i]==i else 0 for i in range(len(J)))
  base=[];links=[];bounds=[koszul(e,Q,c) for c in Q]
  for j,a in enumerate(Q):
   b=tuple(a[k] for k in P)
   if a>b:continue
   if b!=a:
    assert koszul(e,Q,a)==koszul(e,Q,b)==1 and Q.count(a)==Q.count(b)==1
    links.append([j,Q.index(b)])
   base.append(j)
  for j in base:
   a=Q[j];marked=[i for i in B if a[i]]
   if len(marked)!=1 or a[marked[0]]!=1 or any(a[i]%2 for i,k in enumerate(P) if k==i and i not in B):continue
   if tuple(a[k] for k in P)!=a or Q.count(a)!=1:continue
   low=None
   if bounds[j]!=1:
    poss=[k for k,b in enumerate(Q) if k!=j and tuple(b[h] for h in P)==b and
     all(u<=v for u,v in zip(b,a)) and koszul(e,Q,b)==1 and bounds[j]==1+math.prod(comb(n+v-u,n) for n,u,v in zip(e,b,a))]
    if not poss:continue
    low=poss[0]
   kept=[i for i in base if i!=j]
   proj=[tuple(c[i]+(c[P[i]] if P[i]!=i else 0) for i in range(len(P))) for c in (Q[k] for k in kept)]
   if hall(proj,caps):
    return dict(removed=D,kept_rows=J,pencils=B,ambient=e,permutation=P,columns=Q,bounds=bounds,swaps=links,selected_pencil=marked[0],killed=j,lower=low,kept=kept,restricted=proj,dimensions=caps)
 raise ValueError((q,V,U,M))
def main():
 S=rings();stats=collections.defaultdict(Counter);seen=set();assert len(S)==47
 with open('matrices.jsonl','w') as stream:
  for n,a,M,d,q,groups in entries():
   V,U,R=S[n];c=surface(n,tuple(V),tuple(U),tuple(R))
   assert all(not any(v for j,v in enumerate(M[i]) if j not in R) for i in R)
   H=[[M[j][i] for j in R] for i in R]
   t=sum(H[i][i] for i in range(6));assert t in (-2,0,2)
   G=c['gram']
   assert all(sum(H[i][a]*H[j][b]*G[i][j] for i in range(6) for j in range(6))==G[a][b] for a in range(6) for b in range(6))
   proof=None if t!=2 else residual(M,d,q,V,U,R)
   key=(n,tuple(a['pool_permutation']));assert key not in seen;seen.add(key)
   stats[n][t]+=1
   print(json.dumps(dict(Num=n,P=a['pool_permutation'],surface_matrix=H,trace=t,fixed_point=proof),separators=(',',':')),file=stream)
 with open('surfaces.jsonl','w') as f:
  for n,(V,U,R) in sorted(S.items()):
   print(json.dumps(surface(n,tuple(V),tuple(U),tuple(R)),separators=(',',':')),file=f)
 with open('summary.csv','w',encoding='utf-8-sig') as f:
  w=csv.writer(f);w.writerow(['编号','原数值组合','矩阵总数','首轮排除','本轮迹负二排除','本轮迹零排除','本轮迹二固定点排除','固定工作构型余下矩阵'])
  for r in list(csv.reader(open(old/'summary.csv',encoding='utf-8-sig')))[1:]:
   n=int(r[0]);ct=stats.get(n,Counter());assert sum(ct.values())==int(r[-2])
   w.writerow([n,r[2],r[3],int(r[3])-int(r[-2]),ct[-2],ct[0],ct[2],0])
 assert len(seen)==1515
 print('Cases',len(S),'Candidates',len(seen),'Traces',sum(stats.values(),Counter()),'Peak RSS',getrusage(RUSAGE_SELF).ru_maxrss)
if __name__=='__main__':main()
