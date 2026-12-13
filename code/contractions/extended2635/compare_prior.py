"""Compare to an earlier enumeration using characteristic classes and degeneracy numbers."""
from prepare import key
from classify import O
from pathlib import Path
from collections import defaultdict,Counter
import json,gzip,csv,sys
old=Path(sys.argv[1])
def lines(t,p):
    with gzip.open(old/t/(p+'.jsonl.gz'),'rt') as f:
        for row in f:yield json.loads(row)
def run():
    ids={};alltags={};meta={}
    for line in open(O/'numbers.tsv'):
        a,s,e,c,_=line.split('\t');a=int(a);ids[s]=a;meta[a]=int(e),list(map(int,c.split()))
    roots={(int(n),m):int(a) for n,m,a in (l.split() for l in open(O/'index.tsv'))}
    choices=defaultdict(dict)
    for l in open(O/'arrows.tsv'):
        a,r,b,e,cube=map(int,l.split());choices[a][r]=[e,b if b>=0 else None]
    details={}
    for x in map(json.loads,open(O/'blocks.jsonl')):
        a,r,b,typ,I,k,supp,bb,k2,E,Z,cc,vec=x
        details[a,r]=x[:10]
    stats={};total=set()
    for t,tag in [('chosen','C'),('pregraph','F')]:
        seen={};comp=Counter();vmap={}
        for i,M,e,c,opts in lines(t,'states'):
            s=key(M)
            assert s in ids
            a=ids[s];vmap[i]=a
            assert meta[a]==(e,c)
            assert len(opts)==len(M);comp['vertices']+=1
        assert len(set(vmap.values()))==len(vmap)
        assert not set(vmap.values())&total
        total.update(vmap.values())
        for v in lines(t,'roots'):
            if t=='chosen' and v['group']!='extended':continue
            assert roots[v['num'],tag]==vmap[v['id']]==ids[key(v['matrix'])]
            comp['roots']+=1
        for i,M,e,c,opts in lines(t,'states'):
            if i not in vmap:continue
            a=vmap[i];actual={r:[x[0],vmap[x[1]] if x[1]!=None else None] for r,x in enumerate(opts) if x is not None}
            assert actual==choices[a]
            comp['tested']+=len(actual);comp['other_rows']+=len(M)-len(actual)
        degen_ids=set()
        for i,row in lines(t,'degeneracies'):
            assert i not in degen_ids
            degen_ids.add(i)
            if i not in vmap:continue
            a=vmap[i];e=meta[a][0]
            assert {r:2*x for r,x in enumerate(row) if x!=None}=={r:e-b for r,(b,_) in choices[a].items()}
            comp['degeneracies']+=len(choices[a])
        assert degen_ids == set(vmap)
        for x in lines(t,'edges'):
            x[0]=vmap[x[0]];x[2]=vmap[x[2]]
            assert details[x[0],x[1]]==x,(details[x[0],x[1]],x)
            seen[x[0],x[1]]=x[2],x[3]
            comp['edges']+=1
        assert len(seen)==comp['edges']
        assert comp['edges']==sum(b!=None for a in vmap.values() for _,b in choices[a].values())
        no_more=set(vmap.values())-{a for a,r in seen}
        per=defaultdict(set)
        for n,deletions,path,tp,stop in lines(t,'chains'):
            a=roots[n,tag]
            assert vmap[path[0]]==a and len(path)-1==len(deletions)==len(tp)
            L=list(range(1,len(meta[a][1])+1))
            for d,tr,j in zip(deletions,tp,path[1:]):
                r=L.index(d);del L[r]
                b,u=seen[a,r+1]
                assert tr==u and b==vmap[j]
                a=b
            assert stop==(a in no_more)
            code=bytes(deletions)
            assert code not in per[n];per[n].add(code)
            comp['chains']+=1
        counts={int(v['Num']):int(v['nonempty']) for v in csv.DictReader(open(O/'by_number.csv')) if v['mode']==tag}
        assert {n:len(z) for n,z in per.items()}==counts
        stats[t]=dict(comp);print(t,dict(comp),flush=True)
        del per
    assert total==set(ids.values())
    (O/'old_comparison.json').write_text(json.dumps(stats,indent=1)+'\n')
if __name__=='__main__':run()
