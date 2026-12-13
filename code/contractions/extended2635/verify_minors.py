"""Check the archived nonzero minors independently with cofactors and exact fractions.
This checker needs only the witness file and Python's standard library."""
import json,math
from fractions import Fraction
from pathlib import Path
from collections import defaultdict
from itertools import product,combinations_with_replacement
from functools import lru_cache
O=Path(__file__).resolve().parent/'results'
def determinant(cols):
    A=[list(map(Fraction,c)) for c in cols]
    d=Fraction(1)
    for i in range(len(A)):
        j=next(r for r in range(i,len(A)) if A[r][i])
        if i!=j:
            A[i],A[j]=A[j],A[i];d=-d
        p=A[i][i];d*=p
        for r in range(i+1,len(A)):
            f=A[r][i]/p
            for k in range(i,len(A)):A[r][k]-=f*A[i][k]
    return d
def test(q):
    dims=q['dimensions'];U=q['parts'];n=len(U)
    def mons(deg):
        axes=[]
        for h,c in zip(dims,deg):
            i=sum(dims[:len(axes)])+len(axes)
            axes.append(list(combinations_with_replacement(range(i,i+h+1),c)))
        return [sum(t,()) for t in product(*axes)]
    E=list(map(sum,zip(*U)))
    basis=mons(E)
    assert [list(x) for x in basis]==q['target_monomials']
    assert len(basis)==math.prod(math.comb(a+b,b) for a,b in zip(dims,E))
    i=iter(q['matrix_parameters'])
    M=[[{v:next(i) for v in mons(d)} for _ in range(n)] for d in U]
    assert next(i,None)==None
    @lru_cache(None)
    def sub(rows,cols):
        if not rows: return {():1}
        p=defaultdict(int)
        for k,c in enumerate(cols):
            for v,x in M[rows[0]][c].items():
                for w,y in sub(rows[1:],cols[:k]+cols[k+1:]).items():
                    p[tuple(sorted(v+w))]+=(-1)**k*x*y
        return p
    aux=[]
    if q['type'] in ('vii','viii'):
        aux=[{(0,3,a):1,(1,4,a):1} for a in (5,6)]
    elif q['type']=='x' and q['relation']=='rank three Q':
        aux=[{(i,i+3):1 for i in range(3)}]
    elif q['type'] in ('x','xi'):
        aux=[{(0,4):1,(1,3):-1}]
    vectors=[[p.get(m,0) for m in basis] for p in aux]
    assert vectors==q['additional_directions']
    no=lambda r:tuple(i for i in range(n) if i!=r)
    for r in range(n):
        for c in range(n):
            minor=sub(no(r),no(c))
            for v in M[r][c]:
                deriv={tuple(sorted(w+v)):(-1)**(r+c)*z for w,z in minor.items()}
                vectors.append([deriv.get(m,0) for m in basis])
    assert len(set(q['columns']))==len(basis)==q['augmented_rank']
    cols=[vectors[k] for k in q['columns']]
    assert cols==q['minor_columns']
    d=determinant(cols)
    assert d!=0 and d==q['minor']
    return dict(type=q['type'],relation=q['relation'],target=len(basis),added=len(aux),nonzero_minor=int(d))
if __name__=='__main__':
    records=list(map(test,json.loads((O/'determinant_minors.json').read_text())))
    assert len(records)==10 and len({x['type'] for x in records})==9
    (O/'minor_checks.json').write_text(json.dumps(records,indent=2)+'\n')
    print('Independent cofactor and rational determinant checks:',len(records))
