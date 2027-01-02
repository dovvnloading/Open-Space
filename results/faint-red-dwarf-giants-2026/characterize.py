"""Size, shape and companion tests for finalists.  python characterize.py finalists.csv OUT.csv FOLDED.csv [SHARD NSHARD]   (HZ = folder with tails/)
Transit fit: opaque disc on a limb-darkened star, own photometry of every sector, a prior on the star's density, eight free numbers, MCMC errors."""
import sys,os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'): os.environ[k]='1'
import numpy as np,pandas as pd,vet2,srch,types
from scipy.optimize import minimize
from concurrent.futures import ProcessPoolExecutor
U=(0.22,0.33); RR=(np.arange(100)+.5)/100; II=(1-U[0]*(1-np.sqrt(1-RR**2))-U[1]*(1-np.sqrt(1-RR**2))**2)*RR; II=II/II.sum()
_k=None
def table(k,m=140):
  """share of the star's light hidden by a disc of radius k at distance zz"""
  zz=np.linspace(0,1+k+.01,m); a=np.clip((RR[None]**2+zz[:,None]**2-k*k)/np.maximum(2*RR[None]*zz[:,None],1e-9),-1,1); f=np.arccos(a)/np.pi; f=np.where(RR[None]+zz[:,None]<=k,1.,f); return zz,f@II
def model(h,P,k,b,aR,w):
  """h hours from mid-dip, w exposure in hours"""
  zz,f=table(k); th=2*np.pi*(h+np.linspace(-.5,.5,5)[:,None]*w)/24/P; z=np.where(np.cos(th)>0,np.hypot(aR*np.sin(th),b*np.cos(th)),9e9); return np.interp(z,zz,f,right=0.).mean(0)
def mann(K,plx):
  m=K+5*np.log10(plx/100); z=m-7.5; R=1.9515-.3520*m+.01680*m*m; M=10**(-0.642-0.208*z-8.43e-4*z**2+7.87e-3*z**3+1.42e-4*z**4-2.13e-4*z**5); mk=[4.6,5.2,5.7,6.2,6.6,7.1,7.55,7.93,8.36,9.01,9.32,9.69]; te=[3870,3700,3550,3400,3300,3200,3100,3050,2930,2810,2680,2570]; bc=[2.55,2.60,2.64,2.68,2.72,2.77,2.82,2.85,2.90,2.97,3.03,3.10]; L=10**(-.4*(m+np.interp(m,mk,bc)-4.74)); return R,M,L,float(np.interp(m,mk,te)),m
def fit(r):
  r=types.SimpleNamespace(**r); o=dict(gaia=r.gaia)
  try:
    R,M,L_,Te,MK=mann(r.Kmag,r.parallax); F=vet2.flux(r.T); L=vet2.load(r); A=vet2.curves(L,F,int(getattr(r,'sign',1))); X=[]
    for s,(t,x,e,_) in A:
      h=(t-r.t0)/r.P; n=np.round(h); h=(h-n)*r.P*24; m=np.abs(h)<max(3.2*r.D,4); 
      if m.sum()<3: continue
      q=srch.mad(x); ee=np.maximum(e,q)[m]; X.append((h[m],x[m],ee,np.full(m.sum(),s),n[m]))
    h,x,e,s,n=(np.concatenate(z) for z in zip(*X)); w=np.where(s<27,.5,10/60.); rho0=M/R**3
    if len(h)>2500:   # long series: average in narrow bins, old and new cadence and eight stretches of time apart
      g=(np.round(h/(r.D/14)).astype(int)+500)*100+np.minimum(((n-n.min())/max(np.ptp(n),1)*8).astype(int),7)*10+(s<27); u,iv=np.unique(g,return_inverse=True); W=1/e**2; B=np.bincount(iv,W); h,x,n,w=(np.bincount(iv,W*q)/B for q in (h,x,n,w)); e=B**-.5; s=np.zeros(len(h)); binned=True
    else: binned=False
    # local straight baseline per event is already gone; one offset per half of the survey
    def lp(p,parts=False):
      k,b,lr,dt,d0,lj,dP=p
      if not(0.01<k<.6 and 0<=b<1+k and abs(dt)<1.5 and abs(lj)<3): return -np.inf
      aR=4.2083*(r.P**2*np.exp(lr))**(1/3.); hh=h-dt-dP*n/1e3; y=d0-model(hh,r.P,k,b,aR,w); v=(e*np.exp(lj))**2; return -.5*(((x-y)**2/v).clip(0,25)+np.log(v)).sum()-.5*((lr-np.log(rho0))/.20)**2
    dep=max(r.depth,.003); best=None
    for b0 in (.1,.5,.8,.95):
      for k0 in (1,1.25):
        q=minimize(lambda p:-lp(p) if np.isfinite(lp(p)) else 1e9,[k0*np.sqrt(dep),b0,np.log(rho0),0,0,0,0],method='Nelder-Mead',options=dict(maxiter=1500,xatol=1e-4,fatol=1e-2))
        if best is None or q.fun<best.fun: best=q
    g=np.random.default_rng(1); nw=24; p=best.x+g.normal(size=(nw,7))*[.004,.05,.05,.02,.0005,.02,.001]; l=np.array([lp(q) for q in p])
    for i in range(nw):
      while not np.isfinite(l[i]): p[i]=best.x+g.normal(size=7)*[.002,.02,.03,.01,.0003,.01,.0005]; l[i]=lp(p[i])
    C=[]
    for it in range(1200):
      for i in range(nw):
        j=(i+g.integers(1,nw))%nw; z=(1+g.uniform())**2/2; q=p[j]+z*(p[i]-p[j]); v=lp(q)
        if np.log(g.uniform())<6*np.log(z)+v-l[i]: p[i],l[i]=q,v
      if it>450 and it%4==0: C.append(p.copy())
    C=np.concatenate(C); k,b,lr=C[:,0],C[:,1],C[:,2]; rs=R*(1+.035*g.normal(size=len(k))); rp=k*rs/.10276; q=lambda a:(float(np.median(a)),float(.5*(np.percentile(a,84.1)-np.percentile(a,15.9))))
    a=(M*(r.P/365.25)**2)**(1/3.); hi=lambda a:float(np.percentile(a,97.7))
    o.update(k=q(k)[0],k_err=q(k)[1],b=q(b)[0],b_err=q(b)[1],rp_rjup=q(rp)[0],rp_err=q(rp)[1],rp_hi=hi(rp),grazing=float((b+k>1).mean()),rho_ratio=float(np.exp(np.median(lr))/rho0),t0=r.t0+np.median(C[:,3])/24,t0_err=float(C[:,3].std()/24),P=r.P+np.median(C[:,6])/24e3,P_err=float(C[:,6].std()/24e3),R=R,M=M,L=L_,Teff=Te,MK=MK,a_au=a,S=L_/a**2,Teq=float(278.5*(L_/a**2)**.25),binned=int(binned))
    Q=[q for _,q in A]; E=vet2.ev(Q,o['P'],o['t0'],r.D); o['events']=len(E); o['sectors']=sum(len(vet2.ev([q],o['P'],o['t0'],r.D))>0 for q in Q)
    # second eclipse: same box at half phase and the deepest anywhere, as a share of the dip
    Q=[q for _,q in A]; P,t0=o['P'],o['t0']; E=vet2.ev(Q,P,t0,r.D); d,de=vet2.wm(E); E2=vet2.ev(Q,P,t0+P/2,r.D); s2,se=vet2.wm(E2); o.update(depth=d,depth_err=de,sec50=s2,sec50_err=se,glow_hi=max(s2,0)/d+2*se/d)
    odd=E[:,0].astype(int)%2==1; oa,ob=vet2.wm(E[odd]),vet2.wm(E[~odd]); o.update(odd=oa[0],odd_err=oa[1],even=ob[0],even_err=ob[1])
    o['rot']=float(np.median([q[3][0] for q in Q if q[3][0]>0])) if any(q[3][0]>0 for q in Q) else 0.; o['rot_sectors']=int(sum(q[3][0]>0 for q in Q)); v=[(sec,*vet2.wm(vet2.ev([q],P,t0,r.D))) for sec,q in A]; v=[x for x in v if np.isfinite(x[2])]; o['by_sector']=' '.join(f'{a}:{1e3*b:.1f}({1e3*c:.1f})' for a,b,c in v); o['early']=vet2.wm(vet2.ev([q for a,q in A if a<56],P,t0,r.D))[0]; o['late']=vet2.wm(vet2.ev([q for a,q in A if a>=56],P,t0,r.D))[0] if any(a>=56 for a,_ in A) else np.nan
    bn=np.round(h/(10/60.)).astype(int); u=np.unique(bn); fo=pd.DataFrame(dict(gaia=r.gaia,hours=u/6.,flux=[np.average(x[bn==i],weights=1/e[bn==i]**2) for i in u],err=[(1/e[bn==i]**2).sum()**-.5 for i in u])); pb=np.median(C,0); fo['model']=-model(fo.hours.values-0,r.P,pb[0],pb[1],4.2083*(r.P**2*np.exp(pb[2]))**(1/3.),.25); return o,fo
  except Exception as ex: return dict(o,error=repr(ex)[:200]),None
if __name__=='__main__':
  d=pd.read_csv(sys.argv[1]); d=(d.iloc[int(sys.argv[4])::int(sys.argv[5])] if len(sys.argv)>5 else d).to_dict('records'); vet2.G()
  with ProcessPoolExecutor(4) as ex: R=list(ex.map(fit,d))
  pd.DataFrame([a for a,_ in R]).to_csv(sys.argv[2],index=False,float_format='%.8g'); pd.concat([b for _,b in R if b is not None]).to_csv(sys.argv[3],index=False,float_format='%.6g')
