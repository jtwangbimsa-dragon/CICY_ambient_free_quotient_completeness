"""Catalogue links, exact relabellings, and reversible determinant paths."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import json
import sys

BASE = Path(__file__).resolve().parent
ROOT = BASE.parent
D = BASE/'appendix_d'
C = BASE/'checks'
sys.path.insert(0,str(ROOT/'code'))
sys.path.insert(0,str(C/'direct'))
from verify_configuration import _original_matrix_index
from enumerate_moves import canonical, pack
from chow import coefficient
from catalogues.extract import matrix_hash


def records(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        yield from csv.DictReader(stream)


def jsonl(path):
    with path.open(encoding='utf-8') as stream:
        yield from map(json.loads,stream)


def save(path,header,values):
    with path.open('w',encoding='utf-8',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(values)


def compact(value):
    return json.dumps(value,separators=(',',':'))


def key(matrix):
    return canonical(pack([sum(row)-1 for row in matrix],zip(*matrix)))


def relabel(source,target):
    """Return one-based lists r,c such that source[r,c] = target."""
    assert len(source)==len(target) and len(source[0])==len(target[0])
    def visit(perm):
        if len(perm)==len(target):
            locations=defaultdict(list)
            for j,col in enumerate(zip(*(source[i] for i in perm))):
                locations[col].append(j)
            cols=[locations[col].pop() for col in zip(*target)]
            assert [[source[i][j] for j in cols] for i in perm]==target
            return [i+1 for i in perm],[j+1 for j in cols]
        # Match the entire multiset of column prefixes, including repeated columns.
        want=sorted(zip(*target[:len(perm)+1]))
        for i in range(len(source)):
            if i in perm:
                continue
            more=perm+[i]
            if sorted(zip(*(source[k] for k in more)))==want:
                answer=visit(more)
                if answer: return answer
    result=visit([])
    assert result
    return result


def split(matrix,i,append):
    incident=[j for j,x in enumerate(matrix[i]) if x]
    fixed=[j for j,x in enumerate(matrix[i]) if not x]
    assert max(matrix[i])==1
    cols=list(zip(*matrix))
    old=[[x for k,x in enumerate(cols[j]) if k!=i] for j in fixed]
    used=[[x for k,x in enumerate(cols[j]) if k!=i] for j in incident]
    merged=list(map(sum,zip(*used)))
    return list(map(list,zip(*(old+[merged] if append else [merged]+old)))),used,old,merged


def concordance(db,selected,dc,ec):
    ox={}
    for row in records(BASE/'catalogues/oxford.csv'):
        n,j=int(row['Num']),int(row['record'])
        assert (n,j) not in ox
        if n in db:
            assert matrix_hash(db[n][0]) == row['matrix_sha256']
        ox[n,j]=tuple(int(row[c]) for c in ('order','SmallGroups_index','h11','h21','quotient_h11','quotient_h21'))
    gw={}
    for row in records(BASE/'catalogues/gray_wang.csv'):
        n,j=int(row['Num']),int(row['record'])
        assert (n,j) not in gw
        assert matrix_hash(selected[n])==row['matrix_sha256']
        gw[n,j]=tuple(int(row[c]) for c in ('order','smooth','new'))
    assert (len(ox),len(gw))==(1695,129)
    def parts(catalogue):
        nums={n for n,j in catalogue}
        return tuple(map(len,(nums,nums & dc,nums & ec, (nums & db.keys())-dc-ec,nums-db.keys())))
    assert parts(ox)==(195,74,10,87,24) and parts(gw)==(99,0,10,89,0)
    sm={k for k,v in gw.items() if v[1]}
    new={k for k,v in gw.items() if v[2]}
    assert all(k[0] not in dc|ec for k in sm|new)
    assert (len(sm),len(new),len(sm&new),len({k[0] for k in sm&new}))==(74,33,23,20)
    print('Catalogue records: Oxford 1695 on 195 IDs. Cyclic 129 on 99 IDs, smooth 74, new 33, both 23 on 20 IDs.')
    return ox


def direct(db,ox):
    by=Counter(n for n,j in ox)
    links=[]
    for row in records(C/'extra/direct/entries.csv'):
        n,m,count=map(int,(row['Num'],row['Braun_Num'],row['listed']))
        assert count==by[m] and key(db[n][1])==key(db[m][0])
        r,c=relabel(db[n][1],db[m][0])
        links.append((n,m,count,compact(r),compact(c)))
    positives={n:m for n,m,k,_,_ in links if k}
    assert len(links)==4874 and len(positives)==74 and len(set(positives.values()))==55
    assert sum(by[i] for i in set(positives.values()))==216
    assert sum(by[i] for i in positives.values())==282
    save(BASE/'catalogues/direct.csv','Num Original_Num record_count rows columns',sorted(links))
    print('Direct: 4874 relabellings, 74 entries with 55 Oxford IDs and 216 records (282 uses).')
    return positives


def ten(db,ox):
    all_paths=[tuple(row.values()) for row in records(C/'ten_chains.csv')]
    assert all_paths==[tuple(r.values()) for r in records(C/'ten/reconstruction.csv')]
    assert len(set(all_paths))==len(all_paths)==22
    published={int(n):m for n,m in json.loads((C/'oxford_ten.json').read_text()).items()}
    assert published=={int(n):m for n,m in json.loads((C/'ten/oxford_ten.json').read_text()).items()}
    quotient={int(n):(int(a),int(b)) for n,a,b in (r.values() for r in records(C/'ten/quotients.csv'))}
    assert len(quotient)==len(published)==10 and set(quotient)==set(published)
    paths=defaultdict(dict)
    for n,seq,supp,deg in all_paths:
        paths[int(n)][tuple(json.loads(seq))]=json.loads(supp),int(deg)
    rows=[]
    for n,seqs in sorted(paths.items()):
        orig,chosen=db[n]
        assert published[n]==orig
        assert ox[n,1][:2]==(3,1) and ox[n,1][-2:]==quotient[n]
        # Choose the increasing full deletion order. Other orders and proper
        # nonempty prefixes are retained in the two 22-line certificates.
        longest=max(len(x) for x in seqs)
        path=min(x for x in seqs if len(x)==longest)
        assert path==tuple(sorted(path))
        labels=list(range(1,len(chosen)+1))
        M=chosen
        for step,b in enumerate(path,1):
            i=labels.index(b)
            M,used,old,merged=split(M,i,True)
            labels.remove(b)
            assert len(used)==3 and all(sum(v)==1 for v in used)
            support=[j for j,v in enumerate(merged) if v]
            assert len(support)==3 and all(merged[j]==1 and sum(M[j])==2 for j in support)
            outside=[j for j in range(len(M)) if j not in support]
            dims=tuple(sum(M[j])-1 for j in outside)
            assert sum(dims)==len(old)+1
            degree=sum(coefficient(dims,[tuple(col[j] for j in outside) for col in old]).values())
            S=[labels[j] for j in support]
            assert degree>0 and (S,degree)==seqs[path[:step]]
            r,c=relabel(M,orig) if step==longest else (None,None)
            rows.append((n,1,step,b,i+1,compact(S),degree,compact(M),
                         compact(r) if r else '',compact(c) if c else '',*quotient[n]))
    assert len(rows)==14
    save(C/'ten/recovery.csv','Num Oxford_record step chosen_row current_row support_chosen_rows external_degree rows_after_step rows_to_OriginalConf columns_to_OriginalConf quotient_h11 quotient_h21',rows)
    print('C3: 22 nonempty paths with prefixes, 14 deletions on 10 full paths to OriginalConf.')
    return set(quotient)


def appendix(db,selected,ox):
    paths={n:(m,seq,r,c) for n,m,seq,r,c in jsonl(D/'inputs/paths.jsonl')}
    atlas={r['Num']:r for r in jsonl(D/'inputs/atlas.jsonl')}
    # The source atlas includes a single extended example as a control.
    assert len(paths)==311 and atlas.keys()==paths.keys()|{7800}
    assert atlas[7800]['working_conf']==db[7800][1]
    for n,(m,seq,r,c) in paths.items():
        assert m==db[n][0]
        assert selected[n]==atlas[n]['original_selected_conf'] and db[n][1]==atlas[n]['working_conf']
    for n,j,h,g,t in jsonl(D/'inputs/examples.jsonl'):
        assert ox[n,j]==tuple(g+h+t)
    steps=defaultdict(list)
    for row in records(D/'steps.csv'):
        steps[int(row['source'])].append(row)
    links=[]
    for row in records(D/'permutations.csv'):
        m,j=int(row['Oxford']),int(row['record'])
        target,seq,ar,ac=paths[m]
        M=selected[m]
        batch=steps[m]
        assert len(seq)==len(batch)
        assert [x['type'] for x in batch]==row['chain_to_Oxford'].split()
        for step,(i,x) in enumerate(zip(seq,batch),1):
            assert step==int(x['step']) and i+1==int(x['deleted_row'])
            M=split(M,i,False)[0]
        assert M==[[target[a][b] for b in ac] for a in ar]
        tr,tc=relabel(M,target)
        for n in map(int,row['entries'].split()):
            sr,sc=relabel(db[n][1],selected[m])
            links.append((n,m,j,compact(sr),compact(sc),len(seq),compact(tr),compact(tc)))
    assert len(steps)==78 and sum(map(len,steps.values()))==245
    assert len(links)==len({x[0] for x in links})==135
    save(D/'recovery.csv','Num Oxford record rows_to_start columns_to_start steps rows_to_OriginalConf columns_to_OriginalConf',sorted(links))
    print('Appendix D: 135 relabellings, 78 paths, 245 verified steps to catalogue matrices.')
    return {n:(m,j) for n,m,j,*_ in links}


def link():
    db=_original_matrix_index()
    selected={}
    for x in jsonl(ROOT/'data/cicy_criteria_input_7820.jsonl'):
        n=x['Num']
        assert db[n][1]==x['working_conf'] and n not in selected
        selected[n]=x['original_selected_conf']
    assert len(db)==len(selected)==7820
    groups=[]
    for k,size in ((1,4874),(2,2635),(6,4613)):
        file=next(C.glob(f'{k:02}_*.csv'))
        assert file.read_bytes()==(ROOT/'data/chosen_configurations'/file.name).read_bytes()
        if k==1: assert file.read_bytes()==(C/'extra/direct'/file.name).read_bytes()
        nums=set()
        for x in records(file):
            n=int(x['Num'])
            assert n not in nums and db[n][1]==json.loads(x['Chosen configuration matrix'])
            assert [sum(row)-1 for row in db[n][1]]==json.loads(x['Ambient dimensions'])
            nums.add(n)
        assert len(nums)==size
        groups.append(nums)
    dc,ec,simple=groups
    assert not dc & ec and simple <= dc
    for x in records(ROOT/'data/contractions/extended2635/summary_2635.csv'):
        n=int(x['Num'])
        assert n in ec and db[n][0]==json.loads(x['Oxford_matrix'])
        assert db[n][1]==json.loads(x['chosen_matrix'])
    ox=concordance(db,selected,dc,ec)
    listed=direct(db,ox)
    c3=ten(db,ox)
    others=appendix(db,selected,ox)
    return db,dc,ec,simple,ox,listed,c3,others


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    link()
