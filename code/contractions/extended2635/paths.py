"""Count all prefixes and leaves independently. Check all paths reaching the Oxford representative.
An optional separate check compares each of the archived 2,635 paths, after both searches.
"""
from pathlib import Path
from collections import Counter,defaultdict
import itertools,json,csv,sys,zipfile
from prepare import key
from classify import O
def match(s,X):
    """Exact equality of two matrices modulo independent permutations.
    Match rows by recursion. At each depth preserve the multiset of columns
    restricted to assigned rows, and verify the final column permutation."""
    cols=s.split('.');m=len(cols[0])
    if len(X)!=m or len(X[0])!=len(cols):return
    Y=[''.join(str(i) for i in c) for c in zip(*X)]
    cand=[[j for j,x in enumerate(X) if sorted(map(int,(c[i] for c in cols)))==sorted(x)] for i in range(m)]
    if not all(cand):return
    order=sorted(range(m),key=lambda i:len(cand[i]));w=[-1]*m
    def go(k):
        if k==m:
            buckets=defaultdict(list)
            for j,c in enumerate(Y):buckets[''.join(c[i] for i in w)].append(j)
            p=[buckets[c].pop() for c in cols]
            assert sorted(w)==list(range(m)) and sorted(p)==list(range(len(cols)))
            assert all(int(c[i])==X[w[i]][p[j]] for j,c in enumerate(cols) for i in range(m))
            return [[x+1 for x in w],[x+1 for x in p]]
        i=order[k];selected=order[:k+1];lhs=sorted(''.join(c[h] for h in selected) for c in cols)
        for j in cand[i]:
            if j in w: continue
            w[i]=j
            if lhs==sorted(''.join(c[w[h]] for h in selected) for c in Y):
                p=go(k+1)
                if p:return p
            w[i]=-1
    return go(0)
def get():
    data={};states={};keys={};roots={};edges=defaultdict(dict)
    for line in open(O/'catalogue.jsonl'):
        r=json.loads(line);data[r['num']]=r
    for line in open(O/'numbers.tsv'):
        a,key,*_=line.split('\t')
        states[int(a)]=key;keys[key]=int(a)
    for line in open(O/'index.tsv'):
        n,t,v=line.split();roots[int(n),t]=int(v)
    for line in open(O/'blocks.jsonl'):
        a,r,v,t,*_=json.loads(line)
        assert r-1 not in edges[a];edges[a][r-1]=(v,t)
    return data,states,keys,roots,edges
def graph():
    data,S,keys,A,G=get()
    independent={(int(r['Num']),r['mode']):r for r in csv.DictReader(open(O/'cubic_counts.csv'))}
    hits=[];result=[]
    for (n,t),start in A.items():
        X=data[n]['X'];seen={};types=set()
        def visit(v):
            if v in seen:return seen[v]
            P=match(S[v],X)
            if P: assert not G[v],'non-terminal Oxford'
            paths=Counter();leaves=Counter()
            ok=int(bool(P))
            if P:hits.append(dict(Num=n,mode=t,vertex=v,permutation_to_Oxford=P))
            if not G[v]:leaves[0]=1
            for row,(b,typ) in G[v].items():
                types.add(typ)
                sub,end,num=visit(b)
                paths[1]+=1
                for a,z in sub.items():paths[a+1]+=z
                for a,z in end.items():leaves[a+1]+=z
                ok+=num
            seen[v]=(paths,leaves,ok)
            return seen[v]
        paths,end,ox=visit(start);q=independent[n,t]
        # Each outgoing row is a separate choice even if the same target recurs.
        assert [max(paths),sum(paths.values()),sum(end.values())]==list(map(int,(q['depth'],q['paths'],q['maximal'])))
        if t=='F' or not data[n]['graph']:assert ox>0
        result.append(dict(Num=n,mode=t,graph=len(data[n]['graph']),chi=data[n]['chi'],vertices=len(seen),
            edges=sum(len(G[v]) for v in seen),depth=max(paths),nonempty=sum(paths.values()),maximal=sum(end.values()),
            Oxford=ox,types=','.join(sorted(types)),**{'len_'+str(k):paths[k] for k in range(1,8)},
            **{'max_len_'+str(k):end[k] for k in range(1,8)}))
    with (O/'by_number.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(result[0]),lineterminator='\n')
        w.writeheader();w.writerows(result)
    with (O/'Oxford_maps.jsonl').open('w') as f:
        for x in hits:print(json.dumps(x,separators=(',',':')),file=f)
    report={}
    for cat,uu in [('chosen',[r for r in result if r['mode']=='C']),('pregraph',[r for r in result if r['mode']=='F']),
                   ('favourable',[r for r in result if r['mode']=='F' or not r['graph']])]:
        report[cat]=dict(entries=len(uu),depth=max(r['depth'] for r in uu),at_least_one_Oxford=sum(r['Oxford']>0 for r in uu),
            **{k:sum(r[k] for r in uu) for k in uu[0] if k not in ['Num','mode','graph','depth','chi','types']})
    (O/'paths.json').write_text(json.dumps(report,indent=1)+'\n')
    print(json.dumps(report['chosen']));print('Oxford paths, favourable roots:',report['favourable']['Oxford'])
def archived(zpath):
    data,S,K,A,G=get()
    stats=Counter(); pre=Counter()
    with zipfile.ZipFile(zpath) as z,(O/'replayed.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['Num','step','current_row','original_favourable_row','type','from','to'])
        names=[s for s in z.namelist() if s.startswith('verification/construction_chains/paths/Num') and s.endswith('.json')]
        assert len(names)==len(data)
        for n,u in data.items():
            r=json.loads(z.read(f'verification/construction_chains/paths/Num{n:04d}.json'))
            M=r['selected'];g=bool(u['graph']);X=u['X'];order=list(range(1,len(M)+1))
            assert r['Num']==n and M==u['F'] and X==r['original'] and K[key(M)]==A[n,'F' if g else 'C']
            for it,c in enumerate(r['steps'],1):
                j=c['row_zero_based']
                on=[i for i,a in enumerate(M[j]) if a]
                off=[i for i,a in enumerate(M[j]) if not a]
                assert max(M[j])==1 and on==c['selected_columns'] and off==c['outside_columns']
                out=[[sum(y[i] for i in on)]+[y[i] for i in off] for k,y in enumerate(M) if k!=j]
                assert out==c['matrix_after']
                orig=order.pop(j);a=K[key(M)];b=K[key(out)]
                target,typ=G[a][j];assert b==target
                stats[typ]+=1
                if g:pre[typ]+=1
                w.writerow([n,it,j+1,orig,typ,a,b]);M=out
            pp=r['terminal_permutation'];cols=pp['columns_current_to_original'];rows=pp['rows_current_to_original']
            assert sorted(rows)==list(range(len(X))) and sorted(cols)==list(range(len(X[0])))
            assert [[X[x][y] for y in cols] for x in rows]==M and not G[K[key(M)]]
    d=dict(steps=sum(stats.values()),by_type=stats,pregraph_steps=sum(pre.values()),pregraph_type=pre)
    (O/'archive_replay.json').write_text(json.dumps(d,indent=2)+'\n')
    print('Archive:',d)
if __name__=='__main__':
    graph()
    if len(sys.argv)>1:archived(sys.argv[1])
