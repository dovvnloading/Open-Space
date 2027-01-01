"""Merge shard outputs.  python collect.py INDIR OUTDIR
stars.parquet: one row per searched star.  peaks.parquet: every peak with statistic 6.5 or more, real (sign 1) and upside-down (-1).  injections.parquet: every planted planet."""
import sys,glob,gzip,json,pandas as pd,collections
S=[];P=[];I=[];c=collections.Counter()
for f in sorted(glob.glob(sys.argv[1]+'/shard-*.jsonl.gz')):
  for l in gzip.open(f,'rt'):
    r=json.loads(l); c[r['status'][:8]]+=1
    if r['status']!='searched': continue
    i=r['id']; S.append((i,r['ns'],r['days'],r['s'],r['peaks'][0]['stat'] if r['peaks'] else 0.,r['inv'][0]['stat'] if r.get('inv') else float('nan')))
    for s,k in ((1,'peaks'),(-1,'inv')): P+=[dict(x,id=i,sign=s,rank=j) for j,x in enumerate(r.get(k) or []) if x['stat']>=6.5]
    if 'inj' in r: q=r['inj']; t=q.pop('top') or {}; g=q.pop('found') or {}; I.append(dict(q,id=i,topstat=t.get('stat',0.),stat=g.get('stat',0.),Pf=g.get('P'),depth=g.get('depth'),n=g.get('n'),chi2=g.get('chi2'),odd=g.get('odd'),h1=g.get('h1'),h2=g.get('h2'),hd=g.get('hd'),sec=g.get('sec'),osd=g.get('osd'),rotbad=g.get('rotbad')))
o=sys.argv[2]
for n,x in (('stars',pd.DataFrame(S,columns=['id','ns','days','scatter_ppt','top','top_inv'])),('peaks',pd.DataFrame(P)),('injections',pd.DataFrame(I))):
  for k in x.columns:
    if x[k].dtype=='float64' and k not in('P','t0'): x[k]=x[k].astype('f4')
  x.sort_values('id').to_parquet(f'{o}/{n}.parquet',compression='zstd',compression_level=19,index=False); print(n,len(x))
print(dict(c))
