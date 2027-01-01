"""Search one shard of targets.csv.gz.  python scan.py SHARD NSHARD OUTDIR   (env HZ = folder holding tails/)"""
import sys,os,json,gzip,time
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'): os.environ[k]='1'
import numpy as np,pandas as pd,phot,srch,inject
from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor
GO=('t','f','bk','chi','jx','jy')
def flux(T): return 15000*10**(-.4*(T-10))
def mask(Q,c):
  o=[]
  for t,x,e,r in Q:
    h=(t-c['t0'])/c['P']; h=np.abs(h-np.round(h))*c['P']>0.8*c['D']/24
    if h.sum()>50: o.append((t[h],x[h],e[h],r))
  return o
def multi(Q,rho,p1,T,keep=5,thr=7.0):
  out=[]
  for k in range(3):
    o=srch.search(Q,rho,p1=p1,T=T)
    if not o: break
    out+= [dict(c,it=k) for c in (o[:keep] if k==0 else o[:2])]
    if o[0]['stat']<thr: break
    Q=mask(Q,o[0])
    if not Q: break
  return out
def one(r):
  t0=time.time()
  try:
    L=phot.star(G,r.ra,r.dec,r.pmRA,r.pmDEC,ThreadPoolExecutor(8)); F=flux(r.Tmag); rho=r.M/r.R**3
    Q=[(n,srch.prep(*[x[k] for k in GO],F)) for n,_,_,x in L]; names=[n for n,q in Q if q]; Q=[q for _,q in Q if q]
    res=dict(ID=int(r.ID),sectors=names,n_expected=int(r.nsec))
    if not Q: return dict(res,status='no usable sector')
    T=Q[-1][0][-1]-Q[0][0][0]; z=[srch.ses([q],1/24) for q in Q]
    res['s1h']=[round(1e6*float(np.median(1/np.sqrt(y[2])))) if y else None for y in z]
    res['rot']=[[round(q[3][0],4),round(q[3][1],5)] for q in Q]; res['days']=round(sum(len(q[0]) for q in Q)*srch.STEP,1)
    p1=float(np.clip(r.P_02,15,45))
    res['peaks']=multi(Q,rho,p1,T); res['inverted']=multi([(a,-b,c,d) for a,b,c,d in Q],rho,p1,T,keep=3)
    g=np.random.default_rng([20270101,int(r.ID)]); rp=float(np.exp(g.uniform(np.log(.8),np.log(2.5)))); S=float(np.exp(g.uniform(np.log(.25),np.log(2.5))))
    a=np.sqrt(r.L/S); P=float(365.25*np.sqrt(a**3/r.M)); b=float(g.uniform(0,.9)); e=float(Q[0][0][0]+g.uniform(0,P)); res['inj']=dict(rp=rp,S=S,P=P,b=b,t0=e)
    if P<p1:
      h=inject.hook(P,e,rp,r.R,r.M,b); QI=[srch.prep(*[x[k] for k in GO],F,inj=h) for *_,x in L]; QI=[q for q in QI if q]
      o=srch.search(QI,rho,p1=p1,T=T)[:3]; res['inj']['found']=o
      res['inj']['rank']=next((i for i,c in enumerate(o) if abs(c['P']/P-1)<max(0.002,1.5*c['D']/24/T) and hit2(c,e,P)),None)
      res['inj']['alias']=next((i for i,c in enumerate(o) if any(abs(c['P']/(P*m)-1)<max(0.002,1.5*c['D']/24/T) for m in (.5,2,1/3,3,1.5,2/3))),None)
    res['status']='searched'; res['sec']=round(time.time()-t0,1); return res
  except Exception as ex: return dict(ID=int(r.ID),status='error '+repr(ex)[:200])
def hit2(c,e,P):
  x=(c['t0']-e)/P; return abs(x-round(x))*P<1.5*c['D']/24+0.02
def rnd(o):
  if isinstance(o,dict): return {k:rnd(v) for k,v in o.items()}
  if isinstance(o,(list,tuple)): return [rnd(v) for v in o]
  if isinstance(o,(float,np.floating)): return float(f'{o:.9g}')
  return o.item() if isinstance(o,np.generic) else o
if __name__=='__main__':
  s,n,out=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; os.makedirs(out,exist_ok=True)
  d=pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),'targets.csv.gz')); d=d.iloc[s::n]
  if len(sys.argv)>4: d=d.iloc[:int(sys.argv[4])]
  G=phot.Geo(); t=time.time()
  with ProcessPoolExecutor(4) as ex, gzip.open(f'{out}/shard-{s:03d}.jsonl.gz','wt') as f:
    for i,r in enumerate(ex.map(one,[x for _,x in d.iterrows()])):
      f.write(json.dumps(rnd(r))+'\n'); f.flush()
  print(s,len(d),'stars',round(time.time()-t),'s')
