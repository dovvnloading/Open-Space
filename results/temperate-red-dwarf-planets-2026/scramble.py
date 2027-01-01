"""Second null: give every sector of a star a random time shift (coherence between sectors is lost, noise and single-sector structure stay), then search as usual.
python scramble.py N OUT.csv   (env HZ)"""
import sys,numpy as np,pandas as pd,phot,srch
from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor
from scan import GO,flux
import os
H=os.path.dirname(os.path.abspath(__file__))
def one(r):
  try:
    L=phot.star(G,r.ra,r.dec,r.pmRA,r.pmDEC,ThreadPoolExecutor(8)); Q=[q for q in (srch.prep(*[x[k] for k in GO],flux(r.Tmag)) for *_,x in L) if q]
    if len(Q)<2: return None
    T=max(Q[-1][0][-1]-Q[0][0][0],20); g=np.random.default_rng([7,int(r.ID)]); z=[]
    for q in Q: z.append((q[0]+g.uniform(0,30.)+0,)+q[1:])
    # keep sectors in order and non-overlapping
    o=[];last=-1e9
    for q in z:
      s=max(0,last+1-q[0][0]); o.append((q[0]+s,)+q[1:]); last=q[0][-1]+s
    c=srch.search(o,r.M/r.R**3,p1=float(np.clip(r.P_02,15,45)),T=T)[0]; return dict(ID=int(r.ID),nsec=len(Q),stat=c['stat'],P=c['P'],n=c['n'],chi2=c['chi2'],rp=float(r.R/0.009168*np.sqrt(max(c['depth'],0))))
  except Exception: return None
if __name__=='__main__':
  G=phot.Geo(); d=pd.read_csv(H+'/targets.csv.gz'); d=d[d.nsec>=3].sample(int(sys.argv[1]),random_state=7)
  with ProcessPoolExecutor(4) as ex: R=[x for x in ex.map(one,[r for _,r in d.iterrows()]) if x]
  x=pd.DataFrame(R); x.to_csv(sys.argv[2],index=False,float_format='%.6g'); print(len(x),[(t,int((x.stat>=t).sum())) for t in (5.5,6,6.5,7,7.5,8)])
