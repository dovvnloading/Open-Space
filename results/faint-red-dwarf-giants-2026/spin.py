"""Does the star spin in step with the orbit? A heavy companion forces that, a planet cannot.   python spin.py   (HZ = folder with tails/; reads raw cubes) -> spin.csv
Dips are masked. TESS: sum of the sector periodograms. ZTF: all exposures of the star itself, from ztf_exposures.csv.gz."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'): os.environ[k]='1'
import types,numpy as np,pandas as pd,vet2
from astropy.timeseries import LombScargle
from scipy.ndimage import median_filter
from multiprocessing import Pool
H=os.path.dirname(os.path.abspath(__file__))+'/'; J=pd.read_csv(H+'judged.csv').set_index('ID',drop=False); MAD=lambda x:1.48*np.median(abs(x-np.median(x)))
IDS=[155987247,355868304,288674653,468874215,418301338,219518777,257060490,387899332,153977535,399788250,335964312,142749337,156494322,219495914,258875279,165760486,248048675,230066370,198518029,355787036,72516862,289512022]
def out(t,r,wide=1.5): return abs((t-r.t0_fit+r.P_fit/2)%r.P_fit-r.P_fit/2)*24>wide*r.D/2+.5
def one(i):
  r=types.SimpleNamespace(**J.loc[i].to_dict()); F=vet2.flux(r.T); fr=np.arange(1/8,4,1/540); Q=np.zeros(len(fr)); A=[]; ns=0
  for n,x,y,q in vet2.load(r):
    b=np.round(q['t']*48).astype(int); u,k=np.unique(b,return_inverse=True); f=q['f']/F; m=np.array([np.median(f[k==j]) for j in range(len(u))]); t=u/48; d=m-median_filter(m,145,mode='nearest'); ok=out(t,r); g=np.cumsum(np.diff(t,prepend=t[0]-9)>.5)
    for j in np.unique(g): z=t[g==j]; ok[g==j]&=(z-z[0]>.5)&(z[-1]-z>.25)
    if ok.sum()<200: continue
    ok&=abs(d-np.median(d[ok]))<5*MAD(d[ok]); l=LombScargle(t[ok],d[ok]-d[ok].mean(),np.full(ok.sum(),MAD(d[ok]))); Q+=l.power(fr)*ok.sum()/2; A.append(l); ns+=1
  s=(Q-np.median(Q))/MAD(Q); j=s.argmax(); o=dict(TIC=i,orbit_days=r.P_fit,tess_sectors=ns,tess_spin_days=1/fr[j],tess_spin_strength=s[j],tess_wave=np.median([np.hypot(*l.model_parameters(fr[j])[-2:]) for l in A]))
  Z=X[(X.gaia==r.gaia)&(X.sep<1.5)]; T,V,E=[],[],[]
  for _,g in Z.groupby(['filter','object']):
    t=g.btjd.values; v=g.flux.values/g.flux.median(); ok=out(t,r)&(abs(v-1)<5*MAD(v))
    if ok.sum()>9: T.append(t[ok]); V.append(v[ok]-v[ok].mean()); E.append(np.full(ok.sum(),v[ok].std()))
  n=sum(map(len,T)); o['ztf_exposures']=n
  if n>44:
    T,V,E=map(np.concatenate,(T,V,E)); w=1/np.ptp(T)/5; p0=o['tess_spin_days']; l=LombScargle(T,V,E); fr=np.arange(max(1/p0*.97,.02),1/p0*1.03,w); p=l.power(fr); j=p.argmax(); o.update(ztf_spin_days=1/fr[j],ztf_chance=min(1,float(l.false_alarm_probability(p[j],method='single'))*max(1,len(fr)/5)),ztf_wave=np.hypot(*l.model_parameters(fr[j])[-2:]))
  return o
if __name__=='__main__':
  X=pd.read_csv(H+'ztf_exposures.csv.gz',dtype={'object':str})
  with Pool(4) as p: d=pd.DataFrame(p.map(one,IDS,chunksize=1))
  d['ratio']=d.tess_spin_days/d.orbit_days; d.to_csv(H+'spin.csv',index=False,float_format='%.6g'); print(d.round(4).to_string())
