"""Label every edge with original row indices and compare the 71 graph pairs at every state."""
from paths import get
from collections import defaultdict,Counter
from prepare import O
import json,csv
def main():
    data,S,idx,roots,G=get()
    d={}
    for l in open(O/'cubic_states.tsv'):
        n,m,s,k,z,tri=l.rstrip().split('\t');n=int(n)
        deleted=tuple(map(int,s.split(','))) if s else ()
        assert (n,m,deleted) not in d
        d[n,m,deleted]=idx[k]
    ga=Counter();tally=Counter()
    with (O/'labelled_transitions.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['Num','mode','deleted_original_rows','source','current_row','original_row','target','type'])
        for (n,m,ds),v in d.items():
            a=data[n];left=[i for i in range(1,len(a['C'])+1) if i not in ds]
            if not ds: assert roots[n,m]==v
            if a['graph']:
                t=d[n,'F' if m=='C' else 'C',ds]
                assert {i:p for i,(_,p) in G[v].items()}=={i:p for i,(_,p) in G[t].items()}
                assert all(i in left and j in left for _,i,j in a['graph'])
                if m=='F':
                    ga['paired_subsets']+=1;ga['paired_arrows']+=len(G[v])
                    cols=S[v].split('.')
                    for _,i,j in a['graph']:
                        def col(x):return ''.join(str(x if k==i else int(k==j)) for k in left)
                        cols.remove(col(2));cols.extend([col(1),col(1)])
                    assert '.'.join(sorted(cols))==S[t]
            tally[m]+=1
            for i,(b,p) in sorted(G[v].items()):
                r=left[i]
                assert d[n,m,tuple(sorted(ds+(r,)))]==b
                w.writerow([n,m,' '.join(map(str,ds)),v,i+1,r,b,p])
                tally[m+'_arrows']+=1
    q={(int(x['Num']),x['mode']):x for x in csv.DictReader(open(O/'by_number.csv'))}
    rows=defaultdict(list)
    for x in csv.DictReader(open(O/'replayed.csv')):
        rows[int(x['Num'])].append(x)
    assert set(rows)==set(data)
    order='i ii iii iv v vi vii viii ix x xi'.split()
    dist=Counter(); hits=Counter()
    fields='Num,graph_embeddings,euler,chosen_matrices,chosen_row_deletions,max_length,nonempty_chains,maximal_chains,types,favourable_to_Oxford_chains,recorded_length,recorded_favourable_rows,recorded_types,chosen_matrix,favourable_matrix,Oxford_matrix'.split(',')
    with (O/'summary_2635.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(fields)
        for n,a in sorted(data.items()):
            got=q[n,'C'];F=q[n,'F'] if a['graph'] else got
            for k in ('depth','nonempty','maximal','types'):
                assert F[k]==got[k]
            path=rows[n];ty=sorted(got['types'].split(','),key=order.index)
            assert set(x['type'] for x in path)<=set(ty)
            assert int(F['Oxford'])>0
            assert len(path)==len(a['F'])-len(a['X'])
            hits.update(ty)
            dist[int(got['depth'])]+=1
            w.writerow([n,len(a['graph']),a['chi'],got['vertices'],got['edges'],got['depth'],got['nonempty'],got['maximal'],
                ' '.join(ty),F['Oxford'],len(path),' → '.join(x['original_favourable_row'] for x in path),
                ' → '.join(x['type'] for x in path),*[json.dumps(a[k],separators=(',',':')) for k in ['C','F','X']]])
    details=dict(by_subset=tally,graph_comparison=ga,entries_by_max_depth=dist,entries_using_type=hits)
    (O/'labelled_checks.json').write_text(json.dumps(details,sort_keys=True,indent=2)+'\n')
    print(details)
if __name__=='__main__':main()
