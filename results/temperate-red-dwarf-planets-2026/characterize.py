"""Transit fit and sub-pixel dimming position for the survivors, and for known planets as a yardstick.
python characterize.py in.csv out.csv   (env HZ; input columns ID,P,t0,D)
The fit is a small-planet quadratic limb-darkened transit on a circular orbit with the star's own density as a prior;
a second fit frees the density, so that the duration can say which star is being crossed."""
import sys,numpy as np,pandas as pd,vet,srch,phot
from concurrent.futures import ProcessPoolExecutor
U1,U2=.25,.30                       # TESS-band limb darkening of an M4 dwarf (Claret 2017), rounded
AR=lambda P,rho:4.2074*(rho*P*P)**(1/3)   # a/R for density in solar units, P in days
def model(t,P,t0,k,b,rho,ex):
  a=AR(P,rho); m=np.zeros(len(t)); N=7
  for j in range(N):
    ph=2*np.pi*((t+ex*((j+.5)/N-.5)-t0)/P); z=np.hypot(a*np.sin(ph),b*np.cos(ph)); z=np.where(np.cos(ph)>0,z,9.)
    x=np.clip(z,0,1); mu=np.sqrt(1-np.clip(x,0,1)**2); I=(1-U1*(1-mu)-U2*(1-mu)**2)/(1-U1/3-U2/6)
    c=np.clip((1+k-z)/(2*k),0,1); u=2*c-1; cov=np.where(z<=1-k,1.,np.where(z>=1+k,0.,(np.arccos(-np.clip(u,-1,1))+u*np.sqrt(np.clip(1-u*u,0,1)))/np.pi))
    edge=np.clip(1-k/2*0-np.maximum(k-(1-z),0)/2,0,1); mue=np.sqrt(1-np.clip(edge,0,1)**2); Ie=(1-U1*(1-mue)-U2*(1-mue)**2)/(1-U1/3-U2/6)
    m+=k*k*cov*np.where(z<=1-k,I,Ie)/N
  return 1-m
def dur(P,k,b,rho):
  a=AR(P,rho); return np.where(b<1+k,P*24/np.pi*np.arcsin(np.clip(np.sqrt(np.clip((1+k)**2-b*b,0,None))/a,0,1)),0.)
def sample(Q,r,P,t0,D,free,n=1000,W=32,seed=1):
  T=[];X=[];V=[];Ex=[]
  for t,x,e,_ in Q:
    h=(t-t0)/P; h=(h-np.round(h))*P; m=np.abs(h)<max(2.5*D/24,.15)
    ex=max(np.median(np.diff(t)),srch.STEP); T.append(t[m]);X.append(x[m]);V.append(1/e[m]**2);Ex.append(np.full(m.sum(),ex))
  T,X,V,Ex=map(np.concatenate,(T,X,V,Ex)); ep=np.round((T-t0)/P); _,iv=np.unique(ep,return_inverse=True); sw=np.bincount(iv,V)
  rho0=r.M/r.R**3; sr=.14; rng=np.random.default_rng(seed); tc=t0+P*np.round(np.median((T-t0)/P)); span=max(abs(ep).max(),1)
  def lp(q):
    dP,dt,k,b,lr=q
    if not(0<k<.4 and 0<=b<1+k and abs(dt)<D/24 and -4<lr<4 and abs(dP)*span<D/24): return -np.inf
    m=model(T,P+dP,tc+dt,k,b,rho0*np.exp(lr),Ex)-1; y=X-m; c=np.bincount(iv,y*V)/sw   # free level per event
    return -.5*(((y-c[iv])**2*V).sum())-(0 if free else .5*(lr/sr)**2)
  E=vet.at(Q,P,t0,D); k0=np.sqrt(max(vet.dep(E),1e-5)); p=np.c_[rng.normal(0,.1*D/24/span,W),rng.normal(0,.1*D/24,W),k0*rng.uniform(.9,1.15,W),rng.uniform(.05,.6,W),rng.normal(0,.1,W)]
  L=np.array([lp(q) for q in p]); C=[]
  for s in range(n):
    for h in(0,1):
      A=np.arange(h,W,2);B=np.arange(1-h,W,2); z=((rng.random(len(A))+1)**2)/2; j=rng.choice(B,len(A)); q=p[j]+z[:,None]*(p[A]-p[j]); l=np.array([lp(x) for x in q]); a=np.log(rng.random(len(A)))<4*np.log(z)+l-L[A]; p[A[a]]=q[a];L[A[a]]=l[a]
    if s>=n//2: C.append(p.copy())
  C=np.concatenate(C); null=L.max(); X0=-.5*(((X-(np.bincount(iv,X*V)/sw)[iv])**2*V).sum()); return C,rho0,tc,float(2*(null-X0))
def stack(L,P,t0,D,sign=1):
  """vet.image's event-weighted difference image per sector, kept for a fine position fit"""
  h=D/48; o=[]; w=2*phot.R+1; yy,xx=np.mgrid[0:w,0:w]; B=np.c_[np.ones(w*w),(xx-4).ravel()/w,(yy-4).ravel()/w]
  for n,x,y,q in L:
    t=q['t']; m=np.round((t-t0)/P); d=t-t0-m*P; good=(q['bk']<np.median(q['bk'])+max(6*srch.mad(q['bk']),.35*max(np.median(q['bk']),60)))&(q['chi']<np.median(q['chi'])+6*srch.mad(q['chi'])); A=[];W=[]
    for e in np.unique(m):
      i=good&(m==e)&(np.abs(d)<0.9*h); u=good&(m==e)&(np.abs(d)>1.4*h)&(np.abs(d)<1.4*h+max(3*h,.08)); dt=np.median(np.diff(t))
      if i.sum()*dt<0.9*h or u[d<0].sum()*dt<h or u[d>0].sum()*dt<h: continue
      pi=q['pix'][i].mean(0); v=d[u]; Y=np.c_[np.ones(len(v)),v]; c,*_=np.linalg.lstsq(Y,q['pix'][u],rcond=None); r=q['pix'][u]-Y@c
      A.append(sign*(c[0]+c[1]*d[i].mean()-pi)); W.append(r.var(0)*(1/i.sum()+1/u.sum())+1e-6)
    if A:
      A=np.array(A);w1=1/np.array(W); im=(A*w1).sum(0)/w1.sum(0); iv=w1.sum(0); c=q['wcs']; M=np.linalg.inv(np.array([[c['CD1_1'],c['CD1_2']],[c['CD2_1'],c['CD2_2']]])*3600); sw=np.sqrt(iv); Qb,_=np.linalg.qr(B*sw[:,None]); o.append((x,y,M,im,sw,Qb,xx,yy))
  return o
def score(S,E,N):
  a=b=0.
  for x,y,M,im,sw,Qb,xx,yy in S:
    dx,dy=M@np.array([E,N]); p=phot.prf(xx-x-dx,yy-y-dy).ravel()*sw; p=p-Qb@(Qb.T@p); a+=p@(im*sw); b+=p@p
  return a*abs(a)/max(b,1e-9)
def position(S):
  """best position (arcsec E,N of the star), its 1-sigma errors, chi2 of the star's own place against it"""
  from scipy.optimize import minimize
  g=[(score(S,e,n),e,n) for e in np.arange(-15,15.1,5) for n in np.arange(-15,15.1,5)]; s,e,n=max(g); f=minimize(lambda q:-score(S,*q),(e,n),method='Nelder-Mead',options=dict(initial_simplex=[(e,n),(e+2,n),(e,n+2)],xatol=.02,fatol=.01)); e,n=f.x; d=1.5; c=score(S,e,n)
  H=-np.array([[score(S,e+d,n)+score(S,e-d,n)-2*c,(score(S,e+d,n+d)-score(S,e+d,n-d)-score(S,e-d,n+d)+score(S,e-d,n-d))/4],[0,score(S,e,n+d)+score(S,e,n-d)-2*c]])/d**2/2; H[1,0]=H[0,1]; V=np.linalg.inv(H)
  return dict(cen_E=e,cen_N=n,cen_sE=np.sqrt(abs(V[0,0])),cen_sN=np.sqrt(abs(V[1,1])),cen_star_dchi2=c-score(S,0,0),cen_snr=np.sqrt(max(c,0)))
def one(a):
  r,P,t0,D=a; o=dict(ID=int(r.ID),P0=P)
  try:
    F=vet.flux(r.Tmag); L=vet.load(r); Q=vet.curves(L,F); S=stack(L,P,t0,D); o.update(position(S)); o['_S']=S
    for free in(0,1):
      C,rho0,tc,dc=sample(Q,r,P,t0,D,free); k=C[:,2]; rho=rho0*np.exp(C[:,4]); T=dur(P,k,C[:,3],rho); q=lambda v:np.percentile(v,[50,15.87,84.13])
      if not free:
        rng=np.random.default_rng(2); Rs=r.R*rng.normal(1,.04,len(k)); Ms=r.M*rng.normal(1,.03,len(k)); Ls=r.L*rng.normal(1,.10,len(k)); a=(Ms*(P/365.25)**2)**(1/3); Sf=Ls/a**2
        for nm,v in(('P',P+C[:,0]),('t0',tc+C[:,1]),('k',k),('depth_ppt',k*k*1e3),('b',C[:,3]),('T14_h',T),('rp',k*Rs/.009168),('a_au',a),('S',Sf),('Teq0',278.3*Sf**.25)): x=q(v); o[nm]=x[0]; o[nm+'_lo']=x[0]-x[1]; o[nm+'_hi']=x[2]-x[0]
        o.update(R=r.R,M=r.M,Teff=r['T'],L=r.L,Tmag=r.Tmag,dist=1e3/r.plx,dchi2=dc)
      else:
        x=q(rho/rho0); o.update(free_rho=x[0],free_rho_lo=x[0]-x[1],free_rho_hi=x[2]-x[0]); x=q(T); o.update(free_T14=x[0],free_T14_lo=x[0]-x[1],free_T14_hi=x[2]-x[0],free_dchi2=dc)
  except Exception as ex: o['error']=repr(ex)[:200]
  return o
if __name__=='__main__':
  import pickle; d=pd.read_csv(vet.HERE+'/targets.csv.gz').set_index('ID',drop=False); c=pd.read_csv(sys.argv[1]); vet.G()
  with ProcessPoolExecutor(4) as ex: R=list(ex.map(one,[(d.loc[int(x.ID)],x.P,x.t0,x.D) for x in c.itertuples()]))
  pickle.dump({(x['ID'],x['P0']):x.pop('_S',None) for x in R},open(sys.argv[2]+'.pkl','wb')); x=pd.DataFrame(R); x.to_csv(sys.argv[2],index=False,float_format='%.9g')
