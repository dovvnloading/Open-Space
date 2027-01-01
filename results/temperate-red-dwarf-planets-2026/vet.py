"""Apply the ten frozen gates to every peak with statistic >= 7 (real and upside-down).
python vet.py search.jsonl.gz vetted.csv [minstat [shard nshard]]   (env HZ = folder holding tails/)"""
import sys,os,json,gzip,time
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'): os.environ[k]='1'
import numpy as np,pandas as pd,phot,srch
from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor
from scan import GO,flux
HERE=os.path.dirname(os.path.abspath(__file__))
def load(r,pix=True,workers=12):
  """photometry and raw cutouts of one star, all sectors"""
  pool=ThreadPoolExecutor(workers); H=G().find(r.ra,r.dec,r.pmRA,r.pmDEC); J=[]; L=[]
  for n,f,x,y in H:
    z,x0,y0,row=phot.cut(n,f,x,y); J.append((n,x,y,z,x0,y0,[pool.submit(row,j) for j in range(2*phot.R+1)]))
  for n,x,y,z,x0,y0,F in J:
    C=np.array([g.result() for g in F]); q=phot.reduce_cut(C,x,y,x0,y0,z,r.ra,r.dec)
    if q is None: continue
    w=2*phot.R+1; D=C.reshape(w*w,-1).T; t=.5*(z['tstart']+z['tstop']); ok=(z['q']==0)&np.isfinite(D).all(1)&np.isfinite(t)&(D.sum(1)!=0)&(t>1000)
    q['pix']=D[ok] if pix else None; q['wcs']=json.loads(str(z['wcs'])); L.append((n,x-x0,y-y0,q))
  return L
_g=None
def G():
  global _g
  if _g is None: _g=phot.Geo()
  return _g
def curves(L,F,sign=1,key='f',win=1.0):
  o=[]
  for n,x,y,q in L:
    a=dict(q,f=q[key]); p=srch.prep(*[a[k] for k in GO],F,win=win)
    if p: o.append((p[0],sign*p[1],p[2],p[3]))
  return o
def at(Q,P,t0,D):
  S=srch.ses(Q,D/24); return srch.evaluate(Q,P,t0,D/24,S) if S else np.zeros((0,3))
def dep(E): return float((E[:,1]*E[:,2]).sum()/E[:,2].sum()) if len(E) else np.nan
def err(E): return float(1/np.sqrt(E[:,2].sum())) if len(E) else np.inf
def image(L,P,t0,D,sign,F):
  """difference-image position: best offset (arcsec E,N), its significance and how much better it is than the star's own"""
  h=D/48; g=np.arange(-42,42.1,5.25); N=np.zeros((len(g),len(g)));V=N.copy(); w=2*phot.R+1; yy,xx=np.mgrid[0:w,0:w]; tot=0
  B=np.c_[np.ones(w*w),(xx-4).ravel()/w,(yy-4).ravel()/w]; stack=[]
  for n,x,y,q in L:
    t=q['t']; m=np.round((t-t0)/P); d=t-t0-m*P; good=(q['bk']<np.median(q['bk'])+max(6*srch.mad(q['bk']),.35*max(np.median(q['bk']),60)))&(q['chi']<np.median(q['chi'])+6*srch.mad(q['chi']))
    A=[];W=[]
    for e in np.unique(m):
      i=good&(m==e)&(np.abs(d)<0.9*h); o=good&(m==e)&(np.abs(d)>1.4*h)&(np.abs(d)<1.4*h+max(3*h,.08))
      dt=np.median(np.diff(t))
      if i.sum()*dt<0.9*h or o[d<0].sum()*dt<h or o[d>0].sum()*dt<h: continue
      pi=q['pix'][i].mean(0); u=d[o]; X=np.c_[np.ones(len(u)),u]; c,*_=np.linalg.lstsq(X,q['pix'][o],rcond=None); r=q['pix'][o]-X@c
      A.append(sign*(c[0]+c[1]*d[i].mean()-pi)); W.append(r.var(0)*(1/i.sum()+1/o.sum())+1e-6)
    if not A: continue
    A=np.array(A);W=np.array(W); w1=1/W; im=(A*w1).sum(0)/w1.sum(0); iv=w1.sum(0); stack.append((n,im,iv))
    c=q['wcs']; M=np.linalg.inv(np.array([[c['CD1_1'],c['CD1_2']],[c['CD2_1'],c['CD2_2']]])*3600); sw=np.sqrt(iv); Qb,_=np.linalg.qr(B*sw[:,None])
    for a,de in enumerate(g):
      for b,ra in enumerate(g):
        dx,dy=M@np.array([ra,de]); p=phot.prf(xx-x-dx,yy-y-dy).ravel()*sw; p=p-Qb@(Qb.T@p); N[a,b]+=p@(im*sw); V[a,b]+=p@p
  if not V.any(): return dict(off=np.nan,offE=np.nan,offN=np.nan,snr_img=np.nan,snr_star=np.nan,worse=np.nan)
  s=N/np.sqrt(np.maximum(V,1e-9)); a,b=np.unravel_index(np.argmax(s),s.shape); c=len(g)//2
  return dict(off=float(np.hypot(g[a],g[b])),offE=float(g[b]),offN=float(g[a]),snr_img=float(s[a,b]),snr_star=float(s[c,c]),worse=float(np.sqrt(max(s[a,b]**2-max(s[c,c],0)**2,0))))
def vet(a):
  r,c,sign=a; o=dict(ID=int(r.ID),sign=sign,it=c['it'],stat0=c['stat'])
  try:
    F=flux(r.Tmag); rho=r.M/r.R**3; L=load(r); Q=curves(L,F,sign); T=max(Q[-1][0][-1]-Q[0][0][0],20); P,t0,D=c['P'],c['t0'],c['D']; k=int(np.argmin(np.abs(srch.DURS*24-D)))
    f=srch.refine(Q,P,t0,k,T); P,t0,D=f['P'],f['t0'],f['D']; E=at(Q,P,t0,D); d=f['depth']; a_=np.sqrt(r.L)*1
    au=(r.M*(P/365.25)**2)**(1/3); tm=float(srch.t14(P,rho))*24
    o.update(P=P,t0=t0,D=D,stat=f['stat'],mes=f['mes'],n=f['n'],depth=d,derr=err(E),chi2=f['chi2'],smax=f['smax'],rp=float(r.R/0.009168*np.sqrt(max(d,0))),S=float(r.L/au**2),t14max=tm,nsec=len(Q))
    Ea=at(curves(L,F,sign,'ap'),P,t0,D); o.update(ap_depth=dep(Ea),ap_sig=dep(Ea)/err(Ea))
    for w in (0.6,1.6): o[f'stat_w{w}']=srch.refine(curves(L,F,sign,win=w),P,t0,k,T)['stat']
    H=at(Q,P,t0+P/2,D); o.update(half_depth=dep(H),half_sig=dep(H)/err(H) if len(H) else 0)
    e=E[:,0].astype(int)%2; o['oddeven']=float(abs(dep(E[e==0])-dep(E[e==1]))/np.hypot(err(E[e==0]),err(E[e==1]))) if 0<e.sum()<len(e) else 0.
    h=len(E)//2; A,B=E[:h],E[h:]
    if len(E)%2: cw=np.cumsum(E[:,2])/E[:,2].sum(); h=int(np.argmin(np.abs(cw-.5)))+1; A,B=E[:h],E[h:]
    o.update(half1=dep(A)/err(A),half2=dep(B)/err(B) if len(B) else 0,halfdiff=abs(dep(A)-dep(B))/np.hypot(err(A),err(B)) if len(B) else 9)
    rt=[q[3] for q in Q if q[3][0]>0 and q[3][1]>d]; o['rotbad']=int(any(abs(P/(m*p)-1)<.01 for p,_ in rt for m in (1/3,.5,1,2,3))); o['prot']=float(np.median([p for p,_ in rt])) if rt else 0.
    X=[]
    for n,x,y,q in L:
      z=srch.prep(q['t'],q['bk'],q['bk'],q['chi'],q['jx'],q['jy'],max(np.median(q['bk']),60.),flare=False)
      if z: X.append((z[0],-z[1],z[2],z[3]))
    Eb=at(X,P,t0,D); o['bksig']=dep(Eb)/err(Eb) if len(Eb) else 0.
    ed=np.concatenate([[q[0][0]]+[v for i in np.nonzero(np.diff(q[0])>.25)[0] for v in (q[0][i],q[0][i+1])]+[q[0][-1]] for q in Q]); te=t0+E[:,0]*P; near=np.array([np.abs(ed-x).min()<1. for x in te]); o['edge']=float((E[near,1]*E[near,2]).sum()/max((E[:,1]*E[:,2]).sum(),1e-9))
    o.update(image(L,P,t0,D,sign,F))
    g=dict(g1=o['rp']<=4,g2=D<=max(1.6*tm,.5),g3=o['chi2']<=2,g4=.5<=o['ap_depth']/d<=1.7 and o['ap_sig']>=3,g5=min(o['stat_w0.6'],o['stat_w1.6'])>=.75*o['stat'],g6=(o['half_sig']<3.5 or o['half_depth']<.3*d) and o['oddeven']<3,g7=min(o['half1'],o['half2'])>=2.5 and o['halfdiff']<3,g8=not o['rotbad'],g9=o['bksig']<3 and o['edge']<=1/3,g10=o['off']<=21.1 or o['worse']<=3)
    o.update({k:int(v) for k,v in g.items()}); o['npass']=sum(g.values()); o['passed']=int(all(g.values()) and o['stat']>=7)
  except Exception as ex: o['error']=repr(ex)[:150]
  return o
def jobs(f,thr):
  d=pd.read_csv(HERE+'/targets.csv.gz').set_index('ID',drop=False); J=[]
  for l in gzip.open(f,'rt'):
    r=json.loads(l)
    for key,s in (('peaks',1),('inverted',-1)):
      for it in range(3):
        c=[x for x in r.get(key,[]) if x['it']==it]
        # the strongest peak of each pass; harmonics of the same signal are not separate finds
        if c and c[0]['stat']>=thr: J.append((d.loc[r['ID']],c[0],s))
  return J
if __name__=='__main__':
  J=jobs(sys.argv[1],float(sys.argv[3]) if len(sys.argv)>3 else 7.0)
  if len(sys.argv)>5: J=J[int(sys.argv[4])::int(sys.argv[5])]
  print(len(J),'peaks',flush=True); G(); t=time.time(); R=[]
  with ProcessPoolExecutor(4) as ex:
    for i,r in enumerate(ex.map(vet,J)):
      R.append(r)
      if i%50==0: print(i,round(time.time()-t),flush=True); pd.DataFrame(R).to_csv(sys.argv[2],index=False,float_format='%.6g')
  x=pd.DataFrame(R); 
  for c in ('P','t0'): x[c]=x[c].round(6)
  x.to_csv(sys.argv[2],index=False,float_format='%.9g'); print(x.groupby('sign').passed.agg(['size','sum']))
