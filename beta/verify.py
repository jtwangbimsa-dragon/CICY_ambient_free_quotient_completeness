"""Cross-check the released tables and regenerate the per-entry results."""
from collections import Counter, defaultdict
import json
import sys
from links import BASE, C, D, ROOT, records, save, jsonl, link, coefficient


def unique(file):
    table={}
    for row in records(file):
        n,*values=row.values()
        assert int(n) not in table
        table[int(n)]=values
    return table


def involutions(db):
    src=C/'extra'
    lattice=unique(src/'picard/results/lattice.csv')
    assert len(lattice)==172 and Counter(r[0] for r in lattice.values())=={'unit':117,'RR':44,'curve':11}
    assert [sum(int(v[i]) for v in lattice.values()) for i in (1,2,3)]==[513512,30946,4082]
    assert sum(len(json.loads(v[4])) for v in lattice.values())==18
    original={x['Num']:x['rows'] for x in jsonl(src/'picard/open.jsonl')}
    assert original=={n:db[n][1] for n in lattice}
    assert all(x['working_conf']==original[x['Num']] for x in jsonl(src/'picard/working_172.jsonl'))
    screen={}
    for i, (n,j,_,p,_,_,s) in enumerate(jsonl(src/'picard/results/screens.jsonl'),1):
        key=n,tuple(s)
        assert p==2 and key not in screen
        screen[key]=i,j
    assert len(screen)==4082
    surfaces={}
    for i,r in enumerate(jsonl(src/'second/matrices.jsonl'),1):
        key=r['Num'],tuple(r['P'])
        assert key in screen and key not in surfaces
        surfaces[key]=i,r
    assert len(surfaces)==1515
    tally=Counter()
    residual=Counter()
    lines=[]
    counts=Counter()
    for first,r in enumerate(jsonl(src/'first/certificates.jsonl'),1):
        n=r['Num']
        key=n,tuple(r['pool_permutation'])
        line,j=screen.pop(key)
        assert j==r['screen_class']
        proof=r['proof']
        kind=r['status']
        second=tr=bound=degree=''
        if proof:
            assert kind in ('direct','simple','paired')
            assert key not in surfaces
        else:
            second,s=surfaces.pop(key)
            kind='surface'
            tr=s['trace']
            assert tr in (-2,0,2)
            if tr==2:
                f=s['fixed_point']
                bound=f['bounds'][f['killed']]
                e,P=f['ambient'],f['permutation']
                pos=[i for i,k in enumerate(P) if i<=k]
                d=tuple(e[i] if i!=P[i] else e[i]//2 for i in pos)
                q=[tuple(v[i]+(v[P[i]] if i!=P[i] else 0) for i in pos)
                   for v in (f['columns'][h] for h in f['kept'])]
                assert len(q)==sum(d)
                degree=coefficient(d,q).get((0,)*len(d),0)
                assert degree in (2,4)
                residual[bound,degree]+=1
        tally[kind if kind!='surface' else tr]+=1
        lines.append((n,j,line,first,second,kind,tr,bound,degree))
        counts[n]+=1
    assert not screen and not surfaces and counts=={n:int(r[3]) for n,r in lattice.items()}
    assert tally=={'direct':218,'simple':683,'paired':1666,-2:203,0:1273,2:39}
    assert residual=={(3,4):27,(1,4):2,(1,2):10}
    save(D/'involutions.csv','Num number_within_entry screen_line first_line surface_line witness surface_trace b_u top_intersection',lines)
    print('D.1: 513512 lattice matrices, 30946 prime order, 4082 exclusions by 218+683+1666 and 203+1273+39.')
    return set(lattice)


def pairs(dc,ec,c3):
    direct=C/'direct'
    extended=C/'extended'
    candidates={(int(x['entry']),int(x['target_label'])): x['result']=='kept'
                for x in records(direct/'pairs.csv')}
    assert len(candidates)==23608 and sum(candidates.values())==20001
    targets={(int(x['Num']),int(x['Target label'])) for x in records(direct/'reachable.csv')}
    assert targets=={k for k,v in candidates.items() if v}
    assert {n for n,j in targets}==dc and len({j for n,j in targets})==14387
    for x in records(direct/'big_rows.csv'):
        n,j,a,b,c,d=map(int,x.values())
        assert a==b and c==d
        del candidates[n,j]
    assert not candidates
    vertices={int(x['matrix']):int(x['tree']) for x in records(extended/'vertices.csv')}
    assert len(vertices)==74254
    sizes=Counter(vertices.values())
    starts={int(x['Num']):int(x['matrix']) for x in records(extended/'starts.csv')}
    assert starts.keys()==ec
    remaining={(int(r['Num']),int(r['state'])) for r in records(C/'ten/classes.csv')}
    assert len(remaining)==35 and {n for n,j in remaining}==c3
    others={(int(r['source']),int(r['target'])) for r in records(extended/'other_trees.csv')}
    legal=defaultdict(set)
    for t,u in others: legal[t].add(u)
    seen=set()
    known=Counter()
    open_pairs=Counter()
    for row in records(extended/'pairs.csv'):
        n,m=int(row['Num']),int(row['matrix'])
        assert (n,m) not in seen
        seen.add((n,m))
        if n in c3:
            remaining.remove((n,int(row['ten_state'])))
            assert row['status']=='realized'
        else:
            t=vertices[starts[n]]
            u=vertices[m]
            assert (t,u)==(int(row['source_tree']),int(row['target_tree']))
            assert (t==u and row['status']=='realized') or ((t,u) in others and row['status']=='undecided')
        if row['status']=='realized': known[n]+=1
        else: open_pairs[n]+=1
    assert not remaining and len(seen)==66094 and sum(known.values())==65297 and len(open_pairs)==52
    status=unique(BASE/'CICY_2635_status.csv')
    assert set(status)==ec
    for n,v in status.items():
        assert v[0]==('C3' if n in c3 else 'None')
        assert (known[n],known[n]+open_pairs[n],open_pairs[n])==tuple(map(int,v[5:8]))
        assert v[8]==('No' if open_pairs[n] else 'Yes')
        if n not in c3:
            t=vertices[starts[n]]
            assert known[n]==sizes[t] and open_pairs[n]==sum(sizes[u] for u in legal[t])
    print('Direct: 20001 realized pairs. Extended: 65297 realized pairs, 797 undecided on 52 entries.')


def classify(db,dc,ec,simple,ox,listed,c3,others):
    pairs(dc,ec,c3)
    first=involutions(db)
    added=unique(D/'chosen_311.csv')
    assert not dc&ec and db.keys()-dc-ec==added.keys()
    assert set(added)==first|{3918,3966,5252,5636}|others.keys()
    direct=unique(C/'extra/direct/direct_test.csv')
    assert direct.keys()==dc
    rejected={n for n,v in direct.items() if int(v[1])}
    assert len(rejected)==4501
    fixed=list(records(C/'extra/direct/fixed_direct.csv'))
    assert len(fixed)==980 and {int(x['Num']) for x in fixed}==dc-rejected
    survivors=[int(x['Num']) for x in fixed if x['test']=='unresolved']
    assert len(survivors)==153 and set(survivors)==listed.keys()
    assert {int(r['Num']) for r in records(C/'extended_prime.csv')}==c3
    idx=unique(C/'indices.csv')
    assert {n for n,v in idx.items() if int(v[1])==3}==c3 and idx.keys()==ec
    assert {n for n,v in idx.items() if int(v[1])==1}==ec-c3
    extra={x['Num']:x for x in jsonl(C/'extra/picard/e2screen.jsonl')}
    assert extra.keys()==ec and all(x['stage']=='complete' for x in extra.values())
    assert [sum(x.get(k,0) for x in extra.values()) for k in ('count','perm','euler','rest')]==[1929082,6902,1179594,742586]
    lattice=unique(D/'lattice_checks.csv')
    assert {n:int(row[4]) for n,row in lattice.items()}=={3918:32,3966:32,5252:4,6502:2}
    twins=set()
    for n in dc:
        rows=[tuple(v) for v in db[n][1] if sum(v)==2]
        if len(set(rows))<len(rows):
            twins.add(n)
    assert simple==dc-twins and len(twins)==261
    historical=unique(D/'chosen_7820.csv')
    assert historical.keys()==db.keys()
    summary=[]
    breakdown=Counter()
    recurrent=[]
    for n in sorted(db):
        cls='direct' if n in dc else 'extended' if n in ec else 'other'
        positive=n in listed or n in c3 or n in others or n==5636
        obstacle=''
        m=j=''
        if n in dc:
            if positive: m,j=listed[n],1
            evidence='Oxford' if positive else 'prime' if n in rejected else 'fixed_point'
        elif n in ec:
            if positive: m,j=n,1
            evidence='C3_recovery' if positive else 'index'
        else:
            rep,yes,source,group,h,k,l,flag,*_=added[n]
            assert (yes=='Yes')==positive
            if n in others:
                m,j=others[n]
                assert (m,j)==(int(k),int(l)) and int(h)==ox[m,j][4]
                assert ox[m,j][:2]=={'C2':(2,1),'V4':(4,2),'C3':(3,1),'C4':(4,1),'C6':(6,2),'C12':(12,2)}[group]
            evidence='D.1' if n in first else 'D.2' if not positive else 'D.3'
            if flag=='Index': obstacle='row'
            elif flag=='Group': obstacle={'V4':'Klein','C6':'order'}[group]
            elif flag=='Picard rank': obstacle='h11'
            else: assert flag in ('Undecided','Ambient (all)','')
            assert (flag=='Ambient (all)')==(n==6502)
        ambient='yes' if not positive or n in dc|ec or n==6502 else 'counterexample' if obstacle else 'open'
        deform=('excluded' if n in rejected or n in ec-c3 else 'C3_only' if n in c3 else
                'undecided_by_test' if n in dc else 'not_tested')
        repeated=('yes' if n in twins else 'no') if n in dc else ''
        if n in twins:
            conclusion=('excluded throughout deformation type' if n in rejected else
                        'known example, free equivariant deformation along compatible chains' if positive
                        else 'excluded on chosen presentation and compatible chains')
            recurrent.append((n,conclusion))
        existence='yes' if positive else 'no'
        assert historical[n][0]==('有' if positive else '无')
        assert historical[n][1]==('无非平凡自由作用' if not positive else
            {'yes':'全部由环境诱导','open':'尚待判定','counterexample':'有非环境实例'}[ambient])
        breakdown[existence,ambient]+=1
        summary.append((n,cls,existence,ambient,obstacle,deform,repeated,evidence,m,j))
    assert breakdown=={('yes','yes'):85,('yes','open'):68,('yes','counterexample'):67,('no','yes'):7600}
    assert Counter(x[4] for x in summary if x[4])=={'row':33,'Klein':27,'order':1,'h11':6}
    assert sum(x[5]=='excluded' for x in summary)==7126
    assert sum(x[3]=='yes' for x in summary)==7685
    assert len(twins&rejected)==210 and len(twins&listed.keys())==22
    assert unique(C/'coverage_261.csv')=={n:[s] for n,s in recurrent}
    save(BASE/'entries.csv','Num class free_action_on_some_member every_free_action_ambient obstruction_to_ambient deformation_type_exclusion identical_P1_pair evidence Oxford_Num Oxford_record',summary)
    print('7820 IDs. Positive 220 = 85 + 67 + 68. Negative 7600. Ambient 7685. Deformation exclusions 7126.')
    print('Repeated P1 rows: 261 = 210 + 29 + 22.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    classify(*link())
