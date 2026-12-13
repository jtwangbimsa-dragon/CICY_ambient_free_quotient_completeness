"""Output one CSV row per nonempty chain for a given CICY number. No old paths are read."""
import csv,json,sys,argparse,gzip
from pathlib import Path
O=Path(__file__).resolve().parents[3]/'data'/'contractions'/'extended2635'
def main():
    p=argparse.ArgumentParser()
    p.add_argument('number',type=int)
    p.add_argument('--favourable',action='store_true',help='start before graph embeddings')
    args=p.parse_args()
    n=args.number
    meta=next((a for a in map(json.loads,gzip.open(O/'catalogue.jsonl.gz','rt')) if a['num']==n),None)
    if not meta:p.error('Not among the 2635 numbers')
    mode='F' if args.favourable and meta['graph'] else 'C'
    root=next(int(i) for z,b,i in (s.split() for s in open(O/'index.tsv')) if int(z)==n and b==mode)
    expected=next(q for q in csv.DictReader(open(O/'by_number.csv')) if int(q['Num'])==n and q['mode']==mode)
    arrows={}
    for r in csv.DictReader(gzip.open(O/'labelled_transitions.csv.gz','rt')):
        if int(r['Num'])==n and r['mode']==mode:
            k=tuple(map(int,r['deleted_original_rows'].split()))
            arrows.setdefault(k,[]).append((int(r['source']),int(r['original_row']),int(r['target']),r['type']))
    ox={r['vertex'] for r in map(json.loads,open(O/'Oxford_maps.jsonl')) if r['Num']==n and r['mode']==mode}
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['Num','mode','deleted_original_rows_in_order','path_vertices','types','maximal','Oxford'])
    def code(a):return ' '.join(map(str,a))
    cnt=[0,0,0]
    def rec(rows,vs,ts):
        steps=arrows.get(tuple(sorted(rows)),())
        if rows:
            terminal=int(not steps);hit=int(vs[-1] in ox)
            cnt[0]+=1;cnt[1]+=terminal;cnt[2]+=hit
            out.writerow([n,mode,code(rows),code(vs),code(ts),terminal,hit])
        for u,j,v,k in steps:
            assert u==vs[-1] and j not in rows
            rec(rows+[j],vs+[v],ts+[k])
    rec([],[root],[])
    assert cnt==[int(expected[k]) for k in ('nonempty','maximal','Oxford')]
if __name__=='__main__':main()
