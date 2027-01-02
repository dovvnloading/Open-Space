"""How deep is the dip in ZTF, in units of the TESS fit?   python ztf_model.py   reads finalists from judged.csv + ztf_exposures.csv.gz, writes ztf_model.csv
Every clean exposure of the target (within 1.5 arcsec) is compared with the TESS transit model at its own time.  scale = 1: same depth as TESS; 0: no dip."""
import os,sys,numpy as np,pandas as pd,characterize as c
H=os.path.dirname(os.path.abspath(__file__))+'/'
def scale(x,P,t0,k,b,aR,expo=30/3600.):
  h=(x.btjd.values-t0)/P; h=(h-np.round(h))*P*24; m=c.model(h,P,k,b,aR,np.full(len(h),expo)); w=1/x.err.values**2; y=np.zeros(len(x))
  o=x.object.values
  for i in np.unique(o): j=(o==i)&(m<1e-4); q=(o==i); y[q]=np.average(np.clip(x.flux.values[j],1-4*x.err.values[j],1+4*x.err.values[j]),weights=w[j]) if j.any() else 1.
  s=(w*m*m).sum(); return ((w*m*(1-x.flux.values/y)).sum()/s,s**-.5,int((m>.3*m.max()).sum())) if s>0 and m.max()>1e-4 else (0.,np.inf,0)
if __name__=='__main__':
  d=pd.read_csv(H+'judged.csv'); d=d[d.rp_rjup<1.7]; X=pd.read_csv(H+'ztf_exposures.csv.gz',dtype={'object':str}); X=X[X.sep<1.5]; X['err']=X.err.clip(lower=.004); o=[]
  for r in d.itertuples():
    x=X[X.gaia==r.gaia].drop_duplicates(['object','btjd']); aR=4.2083*(r.P_fit**2*r.rho_ratio*r.M/r.R**3)**(1/3.); q=dict(gaia=r.gaia,P=r.P_fit,exposures=len(x))
    for n,z in (('all',x),('g',x[x['filter']=='g']),('r',x[x['filter']=='r'])):
      if not len(z): continue
      s,e,m=scale(z,r.P_fit,r.t0_fit,r.k,r.b,aR); nul=[]
      if np.isfinite(e): nul=[scale(z,r.P_fit,r.t0_fit+f*r.P_fit,r.k,r.b,aR) for f in np.linspace(.04,.96,80)]; nul=np.array([a/b for a,b,_ in nul if np.isfinite(b)])
      sd=max(1.,float(1.4826*np.median(np.abs(nul-np.median(nul))))) if len(nul)>9 else 1.; q.update({n+'_scale':s,n+'_err':e*sd,n+'_sigma':s/(e*sd) if np.isfinite(e) else 0.,n+'_in':m,n+'_other_max':float(nul.max()/sd) if len(nul) else np.nan})
    o.append(q)
  o=pd.DataFrame(o); o.to_csv(H+'ztf_model.csv',index=False,float_format='%.6g'); print(len(o))
