"""Independent vetting of cases X, Y, Z.  python review.py CASE"""
import sys,os,pickle
os.environ['HZ']='/home/user/hz'; C='/home/claude/open-space/results/temperate-red-dwarf-planets-2026'; sys.path[:0]=[C,'/home/user/hz']
import numpy as np,pandas as pd,characterize as ch,vet,srch
from scipy.optimize import minimize,curve_fit
mad=lambda x:1.4826*np.median(np.abs(x-np.median(x)))
T=pd.read_csv(C+'/targets.csv.gz').set_index('ID',drop=False)
def prep(q,F,P,t0,D,key='f',win=1.2,deg=None):
  """own detrending: mask transits, cut scattered-light/jitter outliers, rotation-safe local quadratic with transit masked, 2-sided clip only out of transit"""
  t=q['t'];x=q[key]/F; dt=np.median(np.diff(t)); h=((t-t0)/P); h=(h-np.round(h))*P*24; intr=np.abs(h)<.75*D
  ok=np.isfinite(x)&(q['bk']-np.median(q['bk'])<max(5*mad(q['bk']),.3*max(np.median(q['bk']),60)))&(q['chi']<np.median(q['chi'])+6*mad(q['chi']))
  for j in('jx','jy'): ok&=np.abs(q[j]-np.median(q[j]))<7*mad(q[j])+1e-9
  t,x,h,intr=t[ok],x[ok],h[ok],intr[ok]
  n=max(1,int(round(1/144/dt)))
  if n>1:
    b=np.floor(t*144).astype(int); u,iv,c=np.unique(b,return_inverse=True,return_counts=True); med=pd.Series(x).groupby(iv).median().values; s=np.median(np.abs(np.diff(x)))*1.048; g=np.abs(x-med[iv])<4*s
    c=np.bincount(iv[g],minlength=len(u)); k=c>=max(1,.4*n); xb=np.bincount(iv[g],x[g],len(u))/np.maximum(c,1); tb=np.bincount(iv[g],t[g],len(u))/np.maximum(c,1); t,x,c=tb[k],xb[k],c[k]; h=((t-t0)/P); h=(h-np.round(h))*P*24; intr=np.abs(h)<.75*D
  if len(t)<100: return None
  seg=np.r_[0,np.nonzero(np.diff(t)>.25)[0]+1,len(t)]; o=np.full(len(t),np.nan)
  for a,b in zip(seg[:-1],seg[1:]):
    if b-a<30: continue
    ts,xs,m=t[a:b],x[a:b],~intr[a:b]
    for it in range(3):
      y=np.full(b-a,np.nan)
      for i in range(b-a):
        k=m&(np.abs(ts-ts[i])<win/2)
        if k.sum()<12: continue
        d=(ts[k]-ts[i])/(win/2); w=(1-d*d)**2+1e-3; A=np.c_[np.ones(k.sum()),d,d*d]*np.sqrt(w)[:,None]; y[i]=np.linalg.lstsq(A,xs[k]*np.sqrt(w),rcond=None)[0][0]
      r=xs-y; sg=mad(r[m&np.isfinite(r)]); m2=~intr[a:b]&np.isfinite(r)&(np.abs(r)<3*sg)
      if (m2==m).all(): break
      m=m2
    o[a:b]=r
    flare=(r>3.5*sg)|((r<-4.5*sg)&~intr[a:b]); o[a:b][flare]=np.nan
    o[a:b][:3]=np.nan; o[a:b][-3:]=np.nan
  k=np.isfinite(o); return t[k],o[k],np.full(k.sum(),mad(o[k]))
def data(L,F,P,t0,D,**kw):
  o=[]
  for i,(n,x,y,q) in enumerate(L):
    p=prep(q,F,P,t0,D,**kw)
    if p: o.append((n,)+p)
  return o
def trap(h,d,T,f,c): # T = full duration (h), f = flat fraction
  x=np.abs(h-c); a=T/2; b=a*f; return d*np.clip((a-x)/max(a-b,1e-6),0,1)
def smear(fn,h,ex=1/6.): return sum(fn(h+ex*((j+.5)/5-.5)) for j in range(5))/5
def box(t,x,e,P,t0,D):
  """per-event depths with local baseline"""
  n=np.round((t-t0)/P).astype(int); h=(t-t0-n*P)*24; E=[]
  for u in np.unique(n):
    i=(n==u)&(np.abs(h)<D/2*.9); o=(n==u)&(np.abs(h)>.65*D)&(np.abs(h)<.65*D+4)
    if i.sum()<max(2,.5*D*.9*6) or (o&(h<0)).sum()<4 or (o&(h>0)).sum()<4: continue
    s=e[i][0]; E.append((u,x[o].mean()-x[i].mean(),s*np.sqrt(1/i.sum()+1/o.sum())))
  return np.array(E).reshape(-1,3)
def wm(E): w=1/E[:,2]**2; return (E[:,1]*w).sum()/w.sum(),w.sum()**-.5
def main(c):
  x=pd.read_csv('cases.csv').set_index('case').loc[c]; r=T.loc[int(x.ID)]; P,t0,D=x.P,x.t0,x.D; L=pickle.load(open(f'L_{c}.pkl','rb')); F=15000*10**(-.4*(r.Tmag-10))
  R=data(L,F,P,t0,D); t,f,e=[np.concatenate([q[i] for q in R]) for i in(1,2,3)]
  rho=r.M/r.R**3; aR=4.2074*(rho*P*P)**(1/3); print(c,'P',P,'aR %.1f central T14 %.2f h'%(aR,P*24/np.pi*np.arcsin(1/aR)),'sectors',[q[0][:5] for q in R])
  # refine ephemeris with own chi2
  base=(f**2/e**2).sum()
  def fit(p,t=t,f=f,e=e,full=False):
    dP,dt,d,Tt,fl=p
    if not(.2<Tt<3*D and 0<=fl<=1): return 1e9
    PP=P+dP; n=np.round((t-tc)/PP); h=(t-tc-dt/24-n*PP)*24; m=np.abs(h)<3*D; mod=np.zeros(len(t)); mod[m]=smear(lambda q:trap(q,d,Tt,fl,0),h[m]); y=f+mod; w=1/e**2
    un,iv=np.unique(n[m],return_inverse=True); cc=np.bincount(iv,(y*w)[m])/np.bincount(iv,w[m]); return (((y[m]-cc[iv])**2)*w[m]).sum()
  tc=t0+P*np.round((np.median(t)-t0)/P); span=np.ptp(t)
  best=min((minimize(fit,(0,z,1e-3*v,D*u,fl),method='Nelder-Mead',options=dict(initial_simplex=np.array([(0,z,1e-3*v,D*u,fl)]+[tuple(np.array((0,z,1e-3*v,D*u,fl))+s) for s in np.diag((.3*D/24/span*P*2,.2,1e-3,.3*D,.2 if fl<.5 else -.2))]),maxiter=1500,xatol=1e-7,fatol=.01)) for z in(-.3,0,.3) for v in(3,6) for u in(.7,1.1) for fl in(.1,.8)),key=lambda q:q.fun)
  dP,dt,d,Tt,fl=best.x; null=fit((dP,dt,0,Tt,fl)); P1,t1=P+dP,tc+dt/24; print('trapezoid P %.6f t0 %.4f depth %.2f ppt full dur %.2f h flat frac %.2f dchi2 %.1f'%(P1,t1,d*1e3,Tt,fl,null-best.fun))
  for z in(0,.3,.6,.9,.99): 
    b=min((minimize(lambda q:fit((dP,q[0],q[1],q[2],z)),(dt,d,Tt*u),method='Nelder-Mead',options=dict(xatol=1e-6,fatol=.01)) for u in(.8,1.2)),key=lambda q:q.fun); print('   flat %.2f: dchi2 vs best %.2f  depth %.2f T %.2f'%(z,b.fun-best.fun,b.x[1]*1e3,b.x[2]))
  P,t0=P1,t1; E=box(t,f,e,P,t0,D); dd,de=wm(E); w=1/E[:,2]**2; print('events',len(E),'depth %.2f+-%.2f ppt  SNR %.1f  chi2/n %.2f'%(dd*1e3,de*1e3,dd/de,((E[:,1]-dd)**2*w).sum()/(len(E)-1)))
  print('events:',' '.join('%d@%.0f:%.1f±%.1f'%(a,t0+a*P,b*1e3,s*1e3) for a,b,s in E))
  # empirical noise: same stack at all other phases
  ph=np.arange(1.5*D/24,P-1.5*D/24,D/48); S=[]
  for q in ph:
    G=box(t,f,e,P,t0+q,D)
    if len(G)>=.5*len(E): S.append((q/P,)+wm(G))
  S=np.array(S); s=S[:,1]/S[:,2]; print('other phases: n %d scatter of SNR %.2f max %.1f min %.1f ; max at phase %.3f depth %.2f±%.2f ppt; phase .5: %.2f±%.2f'%(len(s),s.std(),s.max(),s.min(),S[s.argmax(),0],S[s.argmax(),1]*1e3,S[s.argmax(),2]*1e3,*[v*1e3 for v in S[np.argmin(abs(S[:,0]-.5)),1:]])); red=max(1,s.std())
  ev,od=[wm(E[E[:,0].astype(int)%2==z]) for z in(0,1)]; print('even %.2f±%.2f (n%d) odd %.2f±%.2f (n%d)  diff %.1f sigma'%(ev[0]*1e3,ev[1]*1e3,(E[:,0]%2==0).sum(),od[0]*1e3,od[1]*1e3,(E[:,0]%2!=0).sum(),(ev[0]-od[0])/np.hypot(ev[1],od[1])))
  # by year, depth + timing
  yr=np.floor((t-t0)/365.25*1+.5); 
  for u in np.unique(np.round((t-t.min())/365.25)):
    m=np.round((t-t.min())/365.25)==u; G=box(t[m],f[m],e[m],P,t0,D)
    if len(G)==0: continue
    g,ge=wm(G); H=np.arange(-1.,1.01,.05); c2=[]
    n=np.round((t[m]-t0)/P); hh=(t[m]-t0-n*P)*24; k=np.abs(hh)<3*D
    for z in H:
      mo=smear(lambda q:trap(q,d,Tt,fl,z),hh[k]); c2.append((((f[m][k]+mo)/e[m][k])**2).sum())
    c2=np.array(c2); i=c2.argmin(); lim=H[c2<c2.min()+1]; print('  year %d (BTJD %.0f): n %d depth %.2f±%.2f ppt; time offset %.2f h [%.2f,%.2f]'%(u,t[m].mean(),len(G),g*1e3,ge*1e3,H[i],lim.min(),lim.max()))
  for nm,kw in(('aperture',dict(key='ap')),('win .8',dict(win=.8)),('win 2',dict(win=2.))):
    Q=data(L,F,P,t0,D,**kw); G=box(*[np.concatenate([q[i] for q in Q]) for i in(1,2,3)],P,t0,D); print('  ',nm,'depth %.2f±%.2f'%tuple(1e3*v for v in wm(G)))
  # free density transit fits
  Q=[q[1:]+((0,0),) for q in R]
  for free in(0,1):
    Cc,rho0,_,dc=ch.sample(Q,r,P,t0,D,free,n=500); k,b=Cc[:,2],Cc[:,3]; rh=np.exp(Cc[:,4]); q=lambda v:'%.3g [%.3g,%.3g]'%tuple(np.percentile(v,[50,16,84])); print('fit free rho' if free else 'fit star rho','k',q(k),'Rp',q(k*r.R/.009168),'b',q(b),'rho/rho*',q(rh),'T14',q(ch.dur(P,k,b,rho0*rh)),'dchi2 %.1f'%dc,'P(rho/rho*<.5) %.2f'%(rh<.5).mean())
  # position
  X=ch.stack(L,P,t0,D); p=ch.position(X); print('position',{a:round(float(v),2) for a,v in p.items()})
  g=np.arange(-45,45.1,1.5); M=np.array([[ch.score(X,a,b) for a in g] for b in g]); i=np.unravel_index(M.argmax(),M.shape); print('global best E %.1f N %.1f score %.1f; star %.1f'%(g[i[1]],g[i[0]],M.max(),ch.score(X,0,0)))
  # per-year position
  nb=pd.read_csv(f'gaia_{int(x.ID)}.csv')
  top=M.max(); q=[]
  import neighbours; N=neighbours.neighbours(r.ra,r.dec,45)
  for a in N.itertuples():
    ra=10**(-.4*(a.Tmag-r.Tmag))
    if ra<1.05*dd*.5: continue
    # best score within 3.5 arcsec syst
    sc=ch.score(X,a.dE,a.dN); near=max(ch.score(X,a.dE+u,a.dN+v) for u in np.arange(-5.25,5.3,1.75) for v in np.arange(-5.25,5.3,1.75) if np.hypot(u,v)<=5.3)
    # per-pixel PRF light captured in target PRF: approx depth required
    q.append((a.sep,a.dE,a.dN,a.Tmag,ra,sc,near))
  q=pd.DataFrame(q,columns='sep dE dN Tmag ratio score score_within5'.split()); q['dchi2_from_best']=top-q.score; q['dchi2_sys']=top-q.score_within5; print(q.round(3).head(45).to_string())
  # significance of a 4-event secondaries etc saved
  hh=(t-t0)/P; hh=(hh-np.round(hh))*P*24; B=np.arange(-2.5*D,2.5*D+.01,D/5); print('fold(h:ppt):',' '.join('%.1f:%.1f±%.1f'%(a+D/10,f[m].mean()*1e3,1e3*e[m].mean()/m.sum()**.5) for a in B[:-1] for m in[(hh>=a)&(hh<a+D/5)] if m.any()))
  pickle.dump(dict(t=t,f=f,e=e,P=P,t0=t0,D=D,E=E,S=S,dd=dd,de=de,red=red),open(f'R_{c}.pkl','wb'))
if __name__=='__main__': main(sys.argv[1])
