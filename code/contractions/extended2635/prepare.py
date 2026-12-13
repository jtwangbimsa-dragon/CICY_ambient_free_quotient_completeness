"""Read only the chosen extended table and the two catalogue copies. No transition input."""
from pathlib import Path
import re,csv,json,collections,hashlib
base=Path(__file__).resolve().parent
I=base/'input'; O=base/'results'
O.mkdir(exist_ok=True)
def read_ints(s):
    return json.loads(s.replace('{','[').replace('}',']'))
def key(M):
    assert M and len({len(r) for r in M})==1 and all(type(x)==int and 0<=x<=9 for r in M for x in r)
    assert min(map(sum,M))>1 and min(map(sum,zip(*M)))>=2
    assert sum(map(sum,M))-len(M)-len(M[0])==3
    return '.'.join(sorted(''.join(map(str,c)) for c in zip(*M)))
def graph_change(M,T):
    q=list(zip(*M))
    changes=[]
    for j,c in enumerate(q):
        if sum(c)==3 and 2 in c and 1 in c and sum(M[c.index(2)])==2:
            changes.append((j,c.index(2),c.index(1)))
    assert len(set(x[1] for x in changes))==len(changes)
    assert not {x[1] for x in changes}&{x[2] for x in changes}
    for j,r,t in changes:
        v=tuple(int(i in (r,t)) for i in range(len(M)))
        q[j]=v;q.append(v)
    assert key(list(zip(*q)))==key(T)
    return [[j+1,r+1,t+1] for j,r,t in changes]
def catalogues():
    txt=(I/'oxford_cicylist.txt').read_text()
    ox={}
    for b in re.split(r'(?m)^Num\s*:\s*',txt)[1:]:
        num=int(b.split()[0]);assert num not in ox
        M=list(map(read_ints,re.findall(r'(?m)^\s*(\{[0-9, \t]+\})',b)))
        def number(name):return int(re.search(r'\b'+name+r'\s*:\s*(-?\d+)',b)[1])
        assert len(M)==number('NumPs') and len(M[0])==number('NumPol')
        eta=number('Eta');assert eta==2*(number('H11')-number('H21'))
        ox[num]=(M,eta)
    vt={}
    for b in re.split(r'\bNum\s*->\s*',(I/'vt_favourcicylist.m').read_text())[1:]:
        num=int(b.split(',')[0]);assert num not in vt
        M=read_ints(re.search(r'Conf\s*->\s*(\{\{[\s\d,{}]*?\}\})',b)[1])
        c2=read_ints(re.search(r'C2\s*->\s*(\{[\s\d,]*?\})',b)[1])
        h11,h21=[int(re.search(p+r'\s*->\s*(\d+)',b)[1]) for p in ('H11','H21')]
        assert ox[num][1]==2*(h11-h21)
        vt[num]=(M,c2,h11)
    assert set(vt)==set(ox)==set(range(1,7891))
    return ox,vt
def main():
    ox,vt=catalogues();seen=set();gcount=collections.Counter()
    with next(I.glob('02*.csv')).open(encoding='utf-8-sig') as f,(O/'roots.txt').open('w') as f1,(O/'catalogue.jsonl').open('w') as f2:
        for n,d,m,s in list(csv.reader(f))[1:]:
            n=int(n);assert n not in seen;seen.add(n)
            C=json.loads(m); F,c2,h11=vt[n]; X,eta=ox[n]
            assert [sum(r)-1 for r in C]==json.loads(d) and h11==len(C)==len(F)==len(c2)
            assert len(X)<len(F)
            if s=='Favourable':
                assert C==F; g=[]
            else:
                assert s=='Graph of favourable'
                g=graph_change(F,C);assert g
            gcount[len(g)]+=1
            print(n,'C',key(C),file=f1)
            if g:print(n,'F',key(F),file=f1)
            print(json.dumps(dict(num=n,C=C,F=F,X=X,chi=eta,c2=c2,graph=g),separators=(',',':')),file=f2)
    print(len(seen),'entries, graph counts',dict(gcount))
    assert len(seen)==2635
if __name__=='__main__': main()
