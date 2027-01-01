"""Blind search of my own detrended light curves: real, upside-down, and with sectors time-shuffled (both signs). Same statistic for all."""
from r3 import *
import srch,time
def flat(Q):
  o=[]
  for n,t,x,e,_ in Q:
    y=np.empty(len(t)); sg=np.r_[0,np.nonzero(np.diff(t)>.25)[0]+1,len(t)]
    for a,b in zip(sg[:-1],sg[1:]): y[a:b]=x[a:b]-srch.runmed(t[a:b],x[a:b],.7) if b-a>10 else np.nan
    k=np.isfinite(y); o.append((t[k],y[k],e[k],(0.,0.)))
  return o
def cutout(S,P,t0,D): return [(t[m],x[m],e[m],r) for t,x,e,r in S for m in [np.abs((t-t0)/P-np.round((t-t0)/P))*P>.8*D/24]]
def job(a):
  k,mode,seed=a; r,L,F=ld(k); S=flat(prepare(L,F)); res=json.load(open(f'res_{k}.json')); oth={'C05':'C15','C15':'C05','C06':'C08','C08':'C06'}.get(k); T=max(S[-1][0][-1]-S[0][0][0],20)
  if oth: o=json.load(open(f'res_{oth}.json')); S=cutout(S,o['P'],o['t0'],c.loc[oth].duration_h)
  if mode!='real':
    if mode!='inv': S=cutout(S,res['P'],res['t0'],r.duration_h)
    if mode in('inv','sinv'): S=[(t,-x,e,q) for t,x,e,q in S]
    if mode in('shuf','sinv'):
      g=np.random.default_rng(seed); z=[];last=-1e9
      for t,x,e,q in S: u=t+g.uniform(0,25); s=max(0,last+1-u[0]); z.append((u+s,x,e,q)); last=u[-1]+s
      S=z
  t_=time.time(); o=srch.search(S,r.M/r.R**3,p0=1.2,p1=20.,ntop=6,T=T); return k,mode,seed,[(round(q['P'],4),round(q['D'],2),q['n'],round(q['stat'],2)) for q in o[:3]],round(time.time()-t_)
if __name__=='__main__':
  J=[(k,m,s) for k in sys.argv[1].split(',') for m,s in(('real',0),('inv',0),('shuf',1),('shuf',2),('shuf',3),('sinv',4),('sinv',5),('sinv',6))]
  with ProcessPoolExecutor(3) as ex:
    for x in ex.map(job,J): print(*x,flush=True)
