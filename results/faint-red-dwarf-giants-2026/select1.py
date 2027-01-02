"""First selection, the seven frozen rules.  python select1.py  (reads peaks.parquet, targets.parquet; writes first.parquet)"""
import os,numpy as np,pandas as pd
from scan import star
H=os.path.dirname(os.path.abspath(__file__))+'/'
def rules(p):
  n,s=p.n,p.stat; rp=p.R/0.009168*np.sqrt(p.depth.clip(lower=0))
  return pd.DataFrame(dict(r1=(s>=7.5)&((n>=6)|(s>=9)),r2=rp<=22,r3=p.chi2<=4,r4=(p.odd<=4)&(p.h1>=3)&(p.h2>=3)&(p.hd<=5),r5=(p.sec<=np.maximum(6,.3*s))&(p.osd<2),r6=(p.rotbad==0)|(s>=15)))
def same(p,tol=180.):
  """rule 7: the same period and time as a stronger signal within 3 arcminutes"""
  from scipy.spatial import cKDTree
  a,d=np.radians(p.ra.values),np.radians(p.dec.values); X=np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]; T=cKDTree(X); bad=np.zeros(len(p),bool); P,t,s,i,D=p.P.values,p.t0.values,p.stat.values,p.id.values,p.D.values
  for a,b in T.query_pairs(2*np.sin(np.radians(tol/3600)/2)):
    if i[a]==i[b]: continue
    for m in (1,2,.5):
      if abs(P[a]/P[b]/m-1)<.003:
        q=min(P[a],P[b]); x=(t[a]-t[b])/q
        if abs(x-round(x))*q<max(D[a],D[b])/24: bad[a if s[a]<s[b] else b]=True
  return ~bad
if __name__=='__main__':
  p=pd.read_parquet(H+'peaks.parquet'); t=pd.read_parquet(H+'targets.parquet',columns=['source_id','ra','dec','pmra','pmdec','T','MG']).set_index('source_id'); t=t.loc[p.id.values]
  for c in t.columns: p[c]=t[c].values
  p['T']/=1e3; p['MG']/=1e3; p['R']=[star(m)[0] for m in p.MG]; p=p[p.chi2.notna()&p.odd.notna()].reset_index(drop=True); r=rules(p); r['r7']=True
  for s in (1,-1): k=p['sign']==s; r.loc[k,'r7']=same(p[k])
  print('peaks',p['sign'].value_counts().to_dict()); 
  for c in r: print(c,{s:int((r[c]&(p['sign']==s)).sum()) for s in (1,-1)})
  q=p[r.all(axis=1)].sort_values('stat',ascending=False)
  # one row per star and signal: harmonics of the strongest peak are the same find
  keep=[]
  for (i,s),g in q.groupby(['id','sign'],sort=False):
    u=[]
    for k,x in g.iterrows():
      if all(min(abs(x.P/y/m-1) for m in (1,2,3,.5,1/3,1.5,2/3))>.004 for y in u): u.append(x.P); keep.append(k)
  q=q.loc[sorted(keep)]; q.to_parquet(H+'first.parquet',compression='zstd',index=False); print('pass',q['sign'].value_counts().to_dict()); print(pd.crosstab(pd.cut(q.n,[0,3,5,9,99999]),q['sign']))
