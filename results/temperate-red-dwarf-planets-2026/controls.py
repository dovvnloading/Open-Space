"""Same-detector controls: the candidate's exact dip times, measured on its nearest neighbours in the sample.
python controls.py out.csv   (env HZ; 10 stars nearest on the sky to each candidate, other than itself)"""
import sys,numpy as np,pandas as pd,vet,srch
from concurrent.futures import ProcessPoolExecutor
def one(a):
  c,P,t0,D,r,sep=a
  try: L=vet.load(r,pix=False); E=vet.at(vet.curves(L,vet.flux(r.Tmag)),P,t0,D); return dict(candidate=c,control=int(r.ID),sep_deg=sep,Tmag=r.Tmag,events=len(E),sigma=srch.mes(E) if len(E) else np.nan,depth_ppt=vet.dep(E)*1e3,err_ppt=vet.err(E)*1e3)
  except Exception as e: return dict(candidate=c,control=int(r.ID),sep_deg=sep,Tmag=r.Tmag,events=0)
if __name__=='__main__':
  T=pd.read_csv(vet.HERE+'/targets.csv.gz').set_index('ID',drop=False); S=pd.read_csv(vet.HERE+'/signals.csv'); S=S[(S.outcome=='candidate')|((S.TIC==308267017)&(S.period_d>5))]; J=[]; vet.G()
  for s in S.itertuples():
    r=T.loc[s.TIC]; d=np.hypot((T.ra-r.ra)*np.cos(np.radians(r.dec)),T.dec-r.dec); d=d[(d>0.02)].nsmallest(10); J+=[(s.TIC,s.period_d,s.t0_btjd,s.duration_h,T.loc[i],round(float(d[i]),3)) for i in d.index]
  with ProcessPoolExecutor(4) as ex: x=pd.DataFrame(list(ex.map(one,J)))
  x.to_csv(sys.argv[1],index=False,float_format='%.5g'); print(x.groupby('candidate').agg(n=('sigma','count'),max_sep=('sep_deg','max'),events=('events','median'),min=('sigma','min'),max=('sigma','max'),std=('sigma','std')))
