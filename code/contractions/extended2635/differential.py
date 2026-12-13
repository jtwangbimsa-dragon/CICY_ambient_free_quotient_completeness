"""Exact maximal minors of the determinant coefficient maps.
No decomposition formula from the manuscript is used. A nonzero minor over
Z certifies dominance over C, not that all smooth members are in the image."""
from classify import O,pattern
from itertools import permutations,product,combinations_with_replacement
import random,json
def mon(d,e):
    groups=[];start=0
    for n,h in zip(d,e):
        groups.append(list(combinations_with_replacement(range(start,start+n+1),h)))
        start+=n+1
    return [tuple(sum(a,())) for a in product(*groups)]
def pivot(A):
    # Fraction-free Gaussian elimination on the columns. Return original
    # indices of the independent columns and the signed integer determinant.
    B=[list(r) for r in A];idx=[];last=1;sgn=1;m=len(B)
    for j in range(len(B[0])):
        i=len(idx)
        h=next((a for a in range(i,m) if B[a][j]),None)
        if h is None:continue
        if i!=h:
            B[h],B[i]=B[i],B[h];sgn*=-1
        a=B[i][j]
        for r in range(i+1,m):
            v=B[r][j]
            for k in range(j+1,len(B[r])):
                z=a*B[r][k]-v*B[i][k]
                assert z%last==0
                B[r][k]=z//last
            B[r][j]=0
        idx.append(j);last=a
        if len(idx)==m:return idx,sgn*last
    return idx,0
def evaluate(d,u,pars,rules):
    n=len(u);e=tuple(map(sum,zip(*u)));basis=mon(d,e);lookup={t:i for i,t in enumerate(basis)}
    ids=iter(range(len(pars)))
    M=[[[ (q,next(ids)) for q in mon(d,h)] for j in range(n)] for h in u]
    assert next(ids,None) is None
    value=[0]*len(basis)
    for p in permutations(range(n)):
        sign=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        for items in product(*(M[i][v] for i,v in enumerate(p))):
            t=tuple(sorted(sum((x for x,j in items),())))
            coeff=sign
            for x,j in items:coeff*=pars[j]
            value[lookup[t]]+=coeff
    return value
def witness(name,target,terms):
    d,u,Q=pattern(name);n=len(u);e=tuple(map(sum,zip(*u)))
    basis=mon(d,e);lookup={t:i for i,t in enumerate(basis)}
    extra=[]
    for poly in terms:
        v=[0]*len(basis)
        for m,a in poly.items():v[lookup[tuple(sorted(m))]]+=a
        extra.append(v)
    rng=random.Random('CICY '+name+target)
    for trial in range(100):
        x=[rng.randint(-4,4) for h in u for j in range(n) for _ in mon(d,h)]
        val=evaluate(d,u,x,terms)
        jac=[]
        # Each coefficient parameter individually occurs with degree <= 1.
        for j in range(len(x)):
            y=x.copy();y[j]+=1
            jac.append([b-a for a,b in zip(val,evaluate(d,u,y,terms))])
        R,_=pivot(list(zip(*jac)))
        inds,det=pivot(list(zip(*(extra+jac))))
        if det:
            sq=[(extra+jac)[j] for j in inds]
            sub,det2=pivot(list(zip(*sq)))
            assert det2==det and len(sub)==len(basis)
            return dict(type=name,relation=target,dimensions=d,parts=u,target_monomials=basis,
                matrix_parameters=x,characteristic=0,trial=trial,raw_rank=len(R),quotient_dimension=len(basis)-len(extra),
                additional_directions=extra,augmented_rank=len(inds),columns=inds,minor_columns=sq,minor=det)
    raise RuntimeError('No certificate '+name)
def main():
    freq=json.loads((O/'closure.json').read_text())['types']
    types=set(freq['C'])|set(freq['F'])
    entries=[]
    for name in ('i','ii','iii','iv','v','vi','vii','viii','ix','x','xi'):
        if name not in types:continue
        if name in ('vii','viii'):
            entries.append(witness(name,'Q times a', [{(0,3,j):1,(1,4,j):1} for j in (5,6)]))
        elif name in ('x','xi'):
            if name=='x':entries.append(witness('x','rank three Q',[{(0,3):1,(1,4):1,(2,5):1}]))
            entries.append(witness(name,'rank two Q' if name=='x' else 'resultant Delta',[{(0,4):1,(1,3):-1}]))
        else:
            assert not pattern(name)[2]
            entries.append(witness(name,'none',[]))
    assert {r['type'] for r in entries}==types
    (O/'determinant_minors.json').write_text(json.dumps(entries,indent=1)+'\n')
    for r in entries:print(r['type'],r['relation'],r['raw_rank'],r['quotient_dimension'],r['augmented_rank'],r['minor'])
if __name__=='__main__':main()
