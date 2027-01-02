"""Could a neighbour make the dip?  python neighbours.py finalists.csv OUT.csv   (HZ = folder with tails/; needs network for Gaia DR3)
For every Gaia DR3 star within 42 arcsec bright enough to make the dip with a total eclipse: the eclipse it would need, and how much better or worse the lost light fits at its place than at the target's (in sigma, positive = target fits better)."""
import sys,os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'): os.environ[k]='1'
import numpy as np,pandas as pd,vet2,phot,srch,types,tic
from concurrent.futures import ProcessPoolExecutor
def tmag(G,c): c=np.where(np.isfinite(c),c,1.); return G-0.00522555*c**3+0.0891337*c**2-0.633923*c+0.0324473
def stack(L,P,t0,D):
  h=D/48; w=2*phot.R+1; yy,xx=np.mgrid[0:w,0:w]; B=np.c_[np.ones(w*w),(xx-4).ravel()/w,(yy-4).ravel()/w]; S=[]
  for n,x,y,q in L:
    t=q['t']; m=np.round((t-t0)/P); d=t-t0-m*P; good=(q['bk']<np.median(q['bk'])+max(6*srch.mad(q['bk']),.35*max(np.median(q['bk']),60)))&(q['chi']<np.median(q['chi'])+6*srch.mad(q['chi'])); A=[];W=[]; dt=np.median(np.diff(t))
    for e in np.unique(m[np.abs(d)<h]):
      i=good&(m==e)&(np.abs(d)<0.9*h); o=good&(m==e)&(np.abs(d)>1.4*h)&(np.abs(d)<1.4*h+max(3*h,.08))
      if i.sum()*dt<0.9*h or o[d<0].sum()*dt<h or o[d>0].sum()*dt<h: continue
      pi=q['pix'][i].mean(0); u=d[o]; X=np.c_[np.ones(len(u)),u]; c,*_=np.linalg.lstsq(X,q['pix'][o],rcond=None); r=q['pix'][o]-X@c; A.append(c[0]+c[1]*d[i].mean()-pi); W.append(r.var(0)*(1/i.sum()+1/o.sum())+1e-6)
    if not A: continue
    A=np.array(A);w1=1/np.array(W); im=(A*w1).sum(0)/w1.sum(0); iv=w1.sum(0); c=q['wcs']; M=np.linalg.inv(np.array([[c['CD1_1'],c['CD1_2']],[c['CD2_1'],c['CD2_2']]])*3600); sw=np.sqrt(iv); Qb,_=np.linalg.qr(B*sw[:,None]); S.append((x,y,im*sw,sw,Qb,M))
  return S,xx,yy
def snr(S,xx,yy,E,N):
  a=b=0.
  for x,y,im,sw,Qb,M in S: dx,dy=M@np.array([E,N]); p=phot.prf(xx-x-dx,yy-y-dy).ravel()*sw; p=p-Qb@(Qb.T@p); a+=p@im; b+=p@p
  return a/np.sqrt(max(b,1e-9))
def one(r):
  r=types.SimpleNamespace(**r)
  try:
    L=vet2.load(r); S,xx,yy=stack(L,r.P,r.t0,r.D); s0=snr(S,xx,yy,0,0); g=np.arange(-12,12.1,1.5); G=np.array([[snr(S,xx,yy,e,n) for e in g] for n in g]); j=np.unravel_index(np.argmax(G),G.shape); n=tic.near('gaia',r.ra,r.dec,42); n=n[n.source_id.astype('int64')!=int(r.gaia)]; T=tmag(n.phot_g_mean_mag.values,pd.to_numeric(n.bp_rp,errors='coerce').values.astype(float)); need=r.depth*10**(.4*(T-r.T)); o=[]
    for (_,x),q,t in zip(n.iterrows(),need,T):
      if not q<1.1: continue
      E=x.sep*np.sin(np.radians(x.pa)); N=x.sep*np.cos(np.radians(x.pa)); s=snr(S,xx,yy,E,N); o.append((round(x.sep,1),round(float(t),1),round(float(q),3),round(float(np.sign(s0-s)*np.sqrt(abs(s0**2-max(s,0)**2))),1),int(x.source_id)))
    o.sort(key=lambda a:a[3]); return dict(gaia=r.gaia,P=r.P,snr_target=s0,offE=g[j[1]],offN=g[j[0]],off_better=float(np.sqrt(max(G.max()**2-s0**2,0))),near5=int((n.sep<5).sum()),n_capable=len(o),worst_sep=o[0][0] if o else np.nan,worst_T=o[0][1] if o else np.nan,worst_need=o[0][2] if o else np.nan,worst_margin=o[0][3] if o else np.nan,worst_id=o[0][4] if o else 0,capable=' '.join(f'{a[0]}"/T{a[1]}/{a[2]}/{a[3]}' for a in o[:5]))
  except Exception as e: return dict(gaia=r.gaia,P=r.P,error=repr(e)[:150])
if __name__=='__main__':
  d=pd.read_csv(sys.argv[1]); vet2.G()
  with ProcessPoolExecutor(4) as ex: R=list(ex.map(one,d.to_dict('records')))
  pd.DataFrame(R).to_csv(sys.argv[2],index=False,float_format='%.7g'); print(len(R))
