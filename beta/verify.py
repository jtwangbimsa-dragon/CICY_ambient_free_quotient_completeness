"""Cross-check the released tables and regenerate the per-entry results."""
from collections import Counter, defaultdict
import json
import sys
from links import BASE, C, ROOT, records, save, jsonl, link, coefficient


def unique(file):
    table={}
    for row in records(file):
        n,*values=row.values()
        assert int(n) not in table
        table[int(n)]=values
    return table


def pairs(dc):
    direct=C/'direct'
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
    print('Direct class, 23,608 candidates, 20,001 reachable pairs and 14,387 distinct matrices.')


def classify(db,dc,ec,simple,ox,listed,c3):
    assert len(db)==7820 and len(db.keys()-dc-ec)==311
    pairs(dc)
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
    twins=set()
    for n in dc:
        rows=[tuple(v) for v in db[n][1] if sum(v)==2]
        if len(set(rows))<len(rows):
            twins.add(n)
    assert simple==dc-twins and len(twins)==261
    assert len(twins & rejected)==210 and len(twins & listed.keys())==22
    remaining=twins-rejected-listed.keys()
    assert len(remaining)==29 and len(twins-listed.keys())==239
    assert len(dc-listed.keys())==4800 and len(ec-c3)==2625
    assert len(listed)==74 and len(c3)==10 and listed.keys() <= dc
    assert len(simple | (twins-listed.keys()) | ec)==7487
    assert len(rejected | (ec-c3))==7126
    assert len((dc|ec)-(listed.keys()|c3))==7425
    recurrent={}
    summary=[]
    for n in sorted(dc|ec):
        direct_class=n in dc
        cls='direct' if direct_class else 'extended'
        pos=n in listed or n in c3
        m,j=(listed[n] if direct_class else n,1) if pos else ('','')
        evidence=(('Oxford' if pos else 'prime' if n in rejected else 'fixed_point')
                   if direct_class else 'C3_recovery' if pos else 'index')
        deform=('excluded' if n in rejected or n in ec-c3 else 'C3_only' if n in c3 else
                'undecided_by_test')
        repeated=('yes' if n in twins else 'no') if direct_class else ''
        if n in twins:
            conclusion=('excluded throughout deformation type' if n in rejected else
                        'known example, free equivariant deformation along compatible chains' if pos
                        else 'excluded on chosen presentation and compatible chains')
            recurrent[n]=[conclusion]
        summary.append((n,cls,'yes' if pos else 'no','yes',deform,repeated,evidence,m,j))
    assert unique(C/'coverage_261.csv')==recurrent
    save(BASE/'entries.csv','Num class free_action_on_some_member every_free_action_ambient deformation_type_exclusion identical_P1_pair evidence Oxford_Num Oxford_record',summary)
    print('Chosen entries 7509. Listed examples 74 + 10. Chosen exclusions 7425.')
    print('Isomorphism coverage of nontrivial free quotients 7487. Deformation exclusions 7126.')
    print('Repeated P1 rows 261 = 210 + 29 + 22.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    classify(*link())
