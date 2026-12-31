"""Merge the per-tile tables of one run. usage: collect.py IN OUT"""
import sys,glob,json,os,pandas as pd
a,b=sys.argv[1:3]; os.makedirs(b,exist_ok=True)
S=sorted((json.load(open(f)) for f in glob.glob(a+'/**/sum_*.json',recursive=True)),key=lambda s:s['tile']); json.dump(S,open(b+'/tiles.json','w'),indent=0)
C=pd.concat([pd.read_csv(f,dtype={'aw_cc_flags':str,'aw_source_id':str}) for f in sorted(glob.glob(a+'/**/cand_*.csv',recursive=True))],ignore_index=True)
C.to_csv(b+'/candidates.csv.gz',index=False); I=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(a+'/**/inj_*.csv',recursive=True))],ignore_index=True); I.to_csv(b+'/injections.csv.gz',index=False)
C['loose']=(C.inj<0)&(C.n_hi>=8)&(C.n_hi>=.5*C.cov_hi)&(C.c_hi<=.8)&(C.kind!='W')
L=[]
for f in sorted(glob.glob(a+'/**/lc_*.csv.gz',recursive=True)):
    l=pd.read_csv(f)
    if len(l): t=l.tile.iloc[0]; L.append(l[l.o.isin(C.o[C.loose&(C.tile==t)])])
pd.concat(L,ignore_index=True).to_csv(b+'/lightcurves.csv.gz',index=False,float_format='%.7g')
F=[x for f in glob.glob(a+'/**/failed.txt',recursive=True) for x in open(f).read().split('\n') if x]; json.dump(dict(tiles=len(S),failed=F,objects=sum(s['objects'] for s in S),pairs=sum(s['pairs'] for s in S),exposure_reads=sum(s['read'] for s in S)),open(b+'/run.json','w'),indent=1); print(open(b+'/run.json').read())
