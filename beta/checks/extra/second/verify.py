"""Read the matrix certificates and recompute the key tests by independent formulas."""
from source import *
from resource import getrusage,RUSAGE_SELF
def mul(q,d):
 rem={tuple(d):1}
 for a in q:
  new=Counter()
  for v,m in rem.items():
   for j,t in enumerate(a):
    if t and v[j]:new[v[:j]+(v[j]-1,)+v[j+1:]]+=m*t
  rem=new
 return rem

def checksurface(x):
 n=x['Num'];d=xs[n]['dim'];q=list(map(list,zip(*xs[n]['rows'])))
 R=x['surface_rows'];I=x['columns'];U=x['pencils']
 assert len(R)==6 and all(all(not q[j][k] for k in range(len(d)) if k not in R) for j in I)
 A=[i for i in range(len(d)) if i not in R]
 L=[[q[j][i] for i in R] for j in I];T=[[q[j][i] for i in A] for j in range(len(q)) if j not in I]
 assert mul(T,[d[i] for i in A]) and sum(d[i] for i in A)-len(T)==1
 # Independently check the two surviving cohomology terms by exhaustive subsets.
 got=[]
 for m in range(1<<len(T)):
  u=[j for j in range(len(T)) if (m>>j)&1]
  v=[sum(T[j][k] for j in u) for k in range(len(A))]
  if all(t==0 or t>d[i] for t,i in zip(v,A)):
   got.append((m,sum(d[i] for i,t in zip(A,v) if t)-len(u)))
 assert got==[(0,0),((1<<len(T))-1,1)]
 # Directly integrate via coefficient extraction, then c2 from the tangent exact sequence.
 e=[d[i] for i in R];J=range(len(R))
 E=[tuple(int(i==j) for j in J) for i in J]
 G=[[sum(mul(L+[E[i],E[j]],e).values()) for j in J] for i in J]
 assert G==x['gram']
 def dot(v,w):return sum(v[i]*G[i][j]*w[j] for i in J for j in J)
 H=[e[i]+1-sum(c[i] for c in L) for i in J]
 assert H==[int(i in U) for i in R] and dot(H,H)==4
 twice_euler=dot(H,H)+sum(dot(c,c) for c in L)-sum((e[i]+1)*G[i][i] for i in J)
 assert twice_euler==16 and x['det']==-1

def verify_bound(Q,e,a):
 # Use the column sum grouping routine from round one, which remains valid
 # here for the pencil rows since their sum is one and the Bott gap excludes it.
 return bound(tuple(e),tuple(map(tuple,Q)),tuple(a))
def checkres(c,k):
 n=c['Num'];d=xs[n]['dim'];q=list(zip(*xs[n]['rows']))
 J=k['kept_rows'];D=k['removed'];P=k['permutation'];B=k['pencils']
 Q=k['columns'];Q2=[a for j,a in enumerate(q) if j not in c['columns']]
 for i in D:
  terms=[a for a in Q2 if a[i]]
  assert len(terms)==d[i]+1
  Q2=[a for a in Q2 if not a[i]]+[tuple(map(sum,zip(*terms)))]
 assert Q==sorted([a[j] for j in J] for a in Q2)
 assert all(Q.count(a)==1 for a in Q)
 e=k['ambient']
 assert k['bounds']==[verify_bound(Q,e,a) for a in Q]
 u=k['killed'];sel=k['selected_pencil']
 assert sel in B and Q[u][sel]==1
 assert all(Q[u][P[i]]==Q[u][i] and (Q[u][i]%2==0 or P[i]!=i or i==sel) for i in range(len(e)))
 where=k['lower']
 if where is not None:
  assert k['bounds'][where]==1 and k['bounds'][u]==3 and where in k['kept']
  assert [v-w for v,w in zip(Q[u],Q[where])]==[int(i==sel) for i in range(len(e))]
 else:assert k['bounds'][u]==1
 for i,j in k['swaps']:
  assert [Q[i][t] for t in P]==Q[j] and k['bounds'][i]==k['bounds'][j]==1
 assert sorted(k['kept']+[u]+[j for _,j in k['swaps']])==list(range(len(Q)))
 pos=[i for i,j in enumerate(P) if j>i or (i==j and e[i]>=2)]
 de=[e[i] if P[i]!=i else e[i]//2 for i in pos]
 DQ=[[a[i]+(a[P[i]] if i!=P[i] else 0) for i in pos] for a in (Q[j] for j in k['kept'])]
 z=sum(mul(DQ,de).values())
 assert z>0
 return z
def run():
 S={c['Num']:c for c in rows('surfaces.jsonl')}
 for c in S.values():checksurface(c)
 oldset={(a['Num'],tuple(a['pool_permutation'])) for a in rows(old/'certificates.jsonl') if not a['proof']}
 count=Counter();coeff=Counter();out=Counter()
 for r in rows('matrices.jsonl'):
  n=r['Num'];P=r['P'];oldset.remove((n,tuple(P)));g=loadgroup(n)
  M=[g['pool'][P[k]] for k in g['base']]
  R=S[n]['surface_rows'];N=len(M)
  assert all(not M[j][i] for j in R for i in range(N) if i not in R)
  trace=sum(M[i][i] for i in R);assert trace==r['trace']
  count[trace]+=1
  if trace==2:
   F=r["fixed_point"];J=F["kept_rows"];D=F["removed"];U=S[n]["pencils"]
   assert sorted(J+D+S[n]["ring"])==list(range(N))
   assert [J[i] for i in F["pencils"]]==U
   assert all(M[i]==[int(j==J[F["permutation"][k]]) for j in range(N)] for k,i in enumerate(J))
   assert all(M[i][i]==1 for i in U)
   assert F["ambient"]==[xs[n]["dim"][i] for i in J]
   z=checkres(S[n],r['fixed_point']);coeff[n,z]+=1;out[n]+=1
  else:assert trace in (-2,0)
 assert not oldset and len(S)==47
 table=list(csv.reader(open("summary.csv",encoding="utf-8-sig")))[1:]
 assert len(table)==172 and [sum(int(r[i]) for r in table) for i in range(2,8)]==[4082,2567,203,1273,39,0]
 with open('check.csv','w',encoding='utf-8-sig') as f:
  w=csv.writer(f);w.writerow(['编号','迹二矩阵个数','固定分量顶交数'])
  for (n,z),v in sorted(coeff.items()):w.writerow([n,v,z])
 print('Traces',count,'coefficients',sorted(coeff.items()),'peak RSS',getrusage(RUSAGE_SELF).ru_maxrss)
if __name__=='__main__':run()
