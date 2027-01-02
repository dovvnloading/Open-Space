"""Does the companion shine? Measures the dip at every phase of the orbit.   python second_dip.py   (HZ = folder with tails/; reads raw cubes) -> second_dip.csv
A planet this cool cannot give a second dip. Depths in parts per thousand, in the fitted photometry (f) and a plain aperture (ap)."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'): os.environ[k]='1'
import types,numpy as np,pandas as pd,vet2
from multiprocessing import Pool
from spin import J,IDS,H
def one(i):
  r=types.SimpleNamespace(**J.loc[i].to_dict()); P,t0=r.P_fit,r.t0_fit; L=vet2.load(r); F=vet2.flux(r.T); D=max(.5,r.D); o=dict(TIC=i,box_hours=D); w=1.3*D/24/P; ph=np.arange(w,1-w,.25*D/24/P)
  for k in ('f','ap'):
    A=[q for _,q in vet2.curves(L,F,1,k)]; R=[]
    for p in ph:
      E=vet2.ev(A,P,t0+p*P,D)
      if len(E)>2: R.append((p,*vet2.wm(E),len(E)))
    R=np.array(R); z=R[:,1]/R[:,2]; j=z.argmax(); o.update({k+'_phase':R[j,0],k+'_depth':1e3*R[j,1],k+'_sigma':z[j],k+'_events':int(R[j,3]),k+'_strongest_rise':-z.min(),k+'_scatter':z.std(),k+'_limit':1e3*(np.median(R[:,2])*3)})
  return o
if __name__=='__main__':
  with Pool(4) as p: d=pd.DataFrame(p.map(one,IDS,chunksize=1))
  d.to_csv(H+'second_dip.csv',index=False,float_format='%.5g'); print(d.round(3).to_string())
