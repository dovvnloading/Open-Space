"""Search one shard of targets.parquet for box-shaped dips.  python scan.py SHARD NSHARD OUTDIR [LIMIT]
Every star: the light curve. Every second star: the same curve upside down. Every eighth: a planted planet."""
import sys,os,json,gzip,time
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'): os.environ[k]='1'
import numpy as np,pyarrow.parquet as pq,tg,wide,inject
from wide import DURS,STEP
from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor
HERE=os.path.dirname(os.path.abspath(__file__)); P0,P1=0.7,40.
MGX=[8.0,8.2,8.9,9.9,10.9,12.,13.,14.]; RX=[.60,.58,.50,.43,.33,.24,.19,.16]; MX=[.61,.59,.51,.42,.31,.20,.14,.11]; LX=[.085,.072,.042,.022,.0095,.0035,.0018,.0009]
def star(MG): return float(np.interp(MG,MGX,RX)),float(np.interp(MG,MGX,MX)),float(np.exp(np.interp(MG,MGX,np.log(LX))))
def flux(T): return 15000*10**(-.4*(T-10))
def curves(L,F,inj=None,sign=1,win=1.0):
  Q=[z for z in (tg.prep(x,F,win=win,inj=inj) for x in L if x is not None) if z]; Q.sort(key=lambda z:z[0][0]); return [(a,sign*b,c,d) for a,b,c,d in Q]
def mask(Q,P,t0,D):
  o=[]
  for t,x,e,r in Q:
    h=(t-t0)/P; h=np.abs(h-np.round(h))*P>0.8*D/24
    if h.sum()>50: o.append((t[h],x[h],e[h],r))
  return o
def wm(E): w=E[:,2].sum(); return ((E[:,1]*E[:,2]).sum()/w,w**-.5) if len(E) and w>0 else (0.,np.inf)
def checks(Q,c):
  """numbers the frozen gates need, all from the same curves"""
  P,t0,D=c['P'],c['t0'],c['D']; S=wide.ses(Q,D/24); E=wide.evaluate(Q,P,t0,D/24,S); d,e=wm(E); o=dict(derr=e)
  a,b=(wm(E[E[:,0].astype(int)%2==k]) for k in (0,1)); o['odd']=abs(a[0]-b[0])/np.hypot(a[1],b[1]) if np.isfinite(a[1]+b[1]) else 0.
  h=max(len(E)//2,1); a,b=wm(E[:h]),wm(E[h:]); o['h1']=a[0]/a[1]; o['h2']=b[0]/b[1]; o['hd']=abs(a[0]-b[0])/np.hypot(a[1],b[1])
  # every other phase of the same orbit
  n=max(int(P/(0.5*D/24)),8); z=[]
  for p in np.arange(1,n)/n:
    if min(p,1-p)*P<1.3*D/24: continue
    x=wm(wide.evaluate(Q,P,t0+p*P,D/24,S)); z.append((x[0]/x[1],p,x[0]))
  if z: s=np.array(z); k=int(np.argmax(s[:,0])); o.update(sec=float(s[k,0]),secph=float(s[k,1]),secdep=float(s[k,2]),sec50=float(s[np.argmin(np.abs(s[:,1]-.5)),0]),osd=float(s[:,0].std()),omin=float(s[:,0].min()))
  # one observing sector at a time
  sec=np.array([next((i for i,q in enumerate(Q) if q[0][0]-.3<=t0+k*P<=q[0][-1]+.3),-1) for k in E[:,0]]); u=[wm(E[sec==i]) for i in np.unique(sec)]; o['nsec']=len(u); o['loo']=min((wm(E[sec!=i])[0]/wm(E[sec!=i])[1] for i in np.unique(sec)),default=0.) if len(u)>1 else 0.
  rt=[q[3] for q in Q if q[3][0]>0]; o['prot']=rt[0][0] if rt else 0.; o['rotbad']=int(any(abs(P/(m*p)-1)<.015 for p,A in rt if A>.5*d for m in (.5,1,2,3)))
  return o
def find(Q,rho,keep=3,thr=7.,passes=2):
  out=[]; T=max(Q[-1][0][-1]-Q[0][0][0],20.)
  for it in range(passes):
    o=wide.search(Q,rho,p0=P0,p1=P1,ntop=4,T=T)
    if not o: break
    for c in o[:keep if it==0 else 1]:
      c=dict(c,it=it)
      if c['stat']>=6.5: c.update(checks(Q,c))
      out.append(c)
    if o[0]['stat']<thr: break
    Q=mask(Q,o[0]['P'],o[0]['t0'],o[0]['D'])
    if not Q: break
  return out
def hit(c,P,e): x=(c['t0']-e)/P; return abs(c['P']/P-1)<.004 and abs(x-round(x))*P<1.5*c['D']/24+.02
def one(a):
  i,T,MG,secs,L=a; t0=time.time()
  try:
    R,M,Lum=star(MG); F=flux(T); Q=curves(L,F); r=dict(id=int(i),nf=sum(x is not None for x in L))
    if not Q: return dict(r,status='no usable sector')
    rho=M/R**3; r.update(ns=len(Q),days=round(sum(len(q[0]) for q in Q)*STEP,1),s=round(1e3*float(np.median([wide.mad(q[1]) for q in Q])),2)); top=find(Q,rho); r['peaks']=[c for c in top if c['stat']>=5.5][:4] or top[:1]
    if int(i)//128%2==0: r['inv']=find([(a,-b,c,d) for a,b,c,d in Q],rho,keep=1,passes=1)[:1]
    if int(i)//128%8==3:
      g=np.random.default_rng([20270102,int(i)%2**32]); rp=float(np.exp(g.uniform(np.log(3),np.log(14)))); P=float(np.exp(g.uniform(np.log(.8),np.log(38)))); aR=4.2083*(P**2*rho)**(1/3.); b=float(g.uniform(0,.9)); e=float(Q[0][0][0]+g.uniform(0,P))
      h=inject.hook(P,e,rp,R,M,b); o=find(curves(L,F,inj=h),rho,keep=3,passes=1); k=next((j for j,c in enumerate(o) if hit(c,P,e)),None); r['inj']=dict(rp=rp,P=P,b=b,t0=e,rank=k,top=o[0] if o else None,found=o[k] if k is not None else None)
    return dict(r,status='searched',sec=round(time.time()-t0,2))
  except Exception as ex: return dict(id=int(i),status='error '+repr(ex)[:150])
def rnd(o):
  if isinstance(o,dict): return {k:rnd(v) for k,v in o.items()}
  if isinstance(o,(list,tuple)): return [rnd(v) for v in o]
  if isinstance(o,(float,np.floating)): return float(f'{o:.8g}') if abs(o)>100 else float(f'{o:.6g}')
  return o.item() if isinstance(o,np.generic) else o
def block(rows):
  """read one block of stars with many threads, then search it on this core"""
  with ThreadPoolExecutor(12) as p: L=[[p.submit(tg.get,i,int(c)) for c in s] for i,_,_,s in rows]; L=[[x.result() for x in l] for l in L]
  return [json.dumps(rnd(one((*r,l))),separators=(',',':')) for r,l in zip(rows,L)]
if __name__=='__main__':
  s,n,out=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; os.makedirs(out,exist_ok=True)
  d=pq.read_table(HERE+'/targets.parquet',columns=['source_id','T','MG','secs']).to_pydict(); N=len(d['source_id']); ix=range(s,N,n)
  if len(sys.argv)>4: ix=ix[:int(sys.argv[4])]
  rows=[(d['source_id'][i],d['T'][i]/1e3,d['MG'][i]/1e3,d['secs'][i]) for i in ix]; t=time.time(); c={}
  with ProcessPoolExecutor(4) as ex, gzip.open(f'{out}/shard-{s:03d}.jsonl.gz','wt') as f:
    for R in ex.map(block,[rows[i:i+40] for i in range(0,len(rows),40)]):
      for l in R: f.write(l+'\n'); k=json.loads(l)['status'][:8]; c[k]=c.get(k,0)+1
  print(s,len(rows),c,round(time.time()-t),'s')
