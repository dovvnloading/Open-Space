"""Hand-check table for the gate survivors: the signal against every other phase at the same period.
python phase_noise.py candidates_in.csv phase_noise.csv   (env HZ; input columns ID,P,t0,D and optionally sign, -1 for the upside-down curves)"""
import sys,numpy as np,pandas as pd,vet,srch
from concurrent.futures import ProcessPoolExecutor
def one(a):
  r,P,t0,D,sign=a; F=vet.flux(r.Tmag); L=vet.load(r,pix=False); o=dict(ID=int(r.ID),sign=sign,P=P,t0=t0,D=D)
  for key,tag in(('f',''),('ap','ap_')):
    Q=vet.curves(L,F,sign,key); S=srch.ses(Q,D/24); E=srch.evaluate(Q,P,t0,D/24,S); ph=np.arange(0,1,D/24/P/2); M=np.array([srch.mes(srch.evaluate(Q,P,t0+p*P,D/24,S)) for p in ph]); k=np.minimum(ph,1-ph)*P>1.2*D/24
    j=int(np.argmax(np.where(k,M,-9))); o.update({tag+'sigma':srch.mes(E),tag+'depth_ppm':vet.dep(E)*1e6,tag+'err_ppm':vet.err(E)*1e6,tag+'other_max':float(M[j]),tag+'other_max_phase':float(ph[j]),tag+'other_min':float(M[k].min()),tag+'other_std':float(np.std(M[k]))})
    if not tag:
      o['n']=len(E); s=E[:,1]*np.sqrt(E[:,2]); o['best_event_share']=float((E[:,1]*E[:,2]).max()/(E[:,1]*E[:,2]).sum()); X=[vet.at([q],P,t0,D) for q in Q]; X=[x for x in X if len(x)]; d=np.array([vet.dep(x) for x in X]);e=np.array([vet.err(x) for x in X]); o['sectors_with_events']=len(X); o['sectors_dimming']=int((d>0).sum()); m=(d/e**2).sum()/(1/e**2).sum(); o['sector_chi2']=float((((d-m)/e)**2).sum()/max(len(X)-1,1))
  return o
if __name__=='__main__':
  d=pd.read_csv(vet.HERE+'/targets.csv.gz').set_index('ID',drop=False); c=pd.read_csv(sys.argv[1]); vet.G()
  with ProcessPoolExecutor(4) as ex: R=list(ex.map(one,[(d.loc[int(x.ID)],x.P,x.t0,x.D,int(getattr(x,'sign',1))) for x in c.itertuples()]))
  pd.DataFrame(R).to_csv(sys.argv[2],index=False,float_format='%.7g')
