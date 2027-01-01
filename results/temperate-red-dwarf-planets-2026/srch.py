import numpy as np, numba as nb
STEP=10/1440.; DURS=np.array([0.5,0.75,1.0,1.4,2.0,2.8])/24
@nb.njit(cache=True,fastmath=True)
def runmed(t,x,w):
  n=len(t); o=np.empty(n); a=0;b=0
  for i in range(n):
    while t[a]<t[i]-w/2: a+=1
    if b<i: b=i
    while b<n and t[b]<=t[i]+w/2: b+=1
    s=x[a:b]; m=np.median(s)
    d=np.median(np.abs(s-m))*1.4826*4.5+1e-12   # one biweight step
    sw=0.;sx=0.
    for v in s:
      u=(v-m)/d
      if abs(u)<1: k=(1-u*u)**2; sw+=k; sx+=k*v
    o[i]=sx/sw if sw>0 else m
  return o
def mad(x): return 1.4826*np.median(np.abs(x-np.median(x)))
def prep(t,f,bk,chi,jx,jy,F,key='f',win=1.0,flare=True,inj=None):
  """one sector -> binned detrended relative flux (tb,xb,eb) at ~10 min"""
  x=f.astype('f8')/F; dt=np.median(np.diff(t))
  sb=mad(bk); ok=np.isfinite(x)
  db=bk-np.median(bk); ok&=db<max(6*sb,0.35*max(np.median(bk),60.))
  ok&=chi<np.median(chi)+6*mad(chi)
  for j in (jx,jy): ok&=np.abs(j-np.median(j))<8*mad(j)+1e-9
  # drop 0.1 d after / before gaps > 0.25 d
  g=np.nonzero(np.diff(t)>0.25)[0]
  for i in g: ok&=~((t>t[i]-0.1)&(t<=t[i]))&~((t>=t[i+1])&(t<t[i+1]+0.15))
  ok&=(t>t[0]+0.15)&(t<t[-1]-0.1)
  t,x=t[ok],x[ok]
  if len(t)<150: return None
  if inj is not None: x=x+inj(t,dt)
  s=np.median(np.abs(np.diff(x)))*1.048
  if flare:
    m=runmed(t,x,0.25); up=(x-m)>4.5*s; 
    if up.any():
      k=np.nonzero(up)[0]; bad=np.zeros(len(t),bool)
      r=max(1,int(round(0.006/dt)))
      for i in k: bad[max(0,i-1):i+1+r]=True
      t,x=t[~bad],x[~bad]
  # bin to 10 min
  if dt<STEP*0.7:
    b=np.floor(t/STEP).astype('i8'); u,iv,n=np.unique(b,return_inverse=True,return_counts=True)
    xb=np.bincount(iv,x)/n; tb=np.bincount(iv,t)/n; eb=s/np.sqrt(n)
    # one clip pass of single cadences vs bin mean
    o=np.abs(x-xb[iv])>4.5*s; 
    if o.any():
      n2=np.bincount(iv[~o],minlength=len(u)); k=n2>0
      xb=np.bincount(iv[~o],x[~o],minlength=len(u))[k]/n2[k]; tb=tb[k]; eb=s/np.sqrt(n2[k])
  else: tb,xb,eb=t,x,np.full(len(t),s)
  # fast rotation: harmonic model
  rot=(0.,0.)
  T=tb[-1]-tb[0]
  if T>8 and len(tb)>200:
    y=xb-runmed(tb,xb,3.0); wy=1/eb**2
    fr=np.arange(1/2.5,1/0.08,0.15/T); c=ls(tb,y,wy,fr); i=np.argmax(c); pw=c[i]
    if pw>40:
      fb=fr[i]
      for it in range(3):
        ph=2*np.pi*tb*fb; A=np.column_stack([np.ones(len(tb))]+[q(k*ph) for k in range(1,5) for q in (np.sin,np.cos)])
        # allow slow amplitude change
        z=(tb-tb.mean())/T; A=np.column_stack([A,A[:,1:5]*z[:,None]])
        k=np.ones(len(tb),bool)
        for _ in range(4):
          q_,*_r=np.linalg.lstsq(A[k]/eb[k,None],y[k]/eb[k],rcond=None); r=y-A@q_; k=np.abs(r)<3.5*max(mad(r),1e-9)
        xb=xb-A@q_; y=xb-runmed(tb,xb,3.0)
        rot=(1/fr[i],float(np.std(A@q_))) if it==0 else rot
        c=ls(tb,y,wy,fr); i2=np.argmax(c)
        if c[i2]<40: break
        fb=fr[i2]
  # detrend by segment
  out=np.empty(len(tb)); seg=np.r_[0,np.nonzero(np.diff(tb)>0.25)[0]+1,len(tb)]
  for a,b in zip(seg[:-1],seg[1:]):
    out[a:b]=xb[a:b]-runmed(tb[a:b],xb[a:b],win) if b-a>10 else np.nan
  k=np.isfinite(out); return tb[k],out[k],eb[k],rot
@nb.njit(cache=True,fastmath=True)
def ls(t,y,w,fr):
  n=len(t); o=np.zeros(len(fr)); tp=2*np.pi
  W=w.sum(); 
  for j in range(len(fr)):
    c=0.;s=0.;cc=0.;ss=0.
    for i in range(n):
      a=tp*((t[i]-t[0])*fr[j]%1.0); ca=np.cos(a); sa=np.sin(a); c+=w[i]*y[i]*ca; s+=w[i]*y[i]*sa; cc+=w[i]*ca*ca; ss+=w[i]*sa*sa
    o[j]=(c*c/cc+s*s/ss)/2
  return o
@nb.njit(cache=True,fastmath=True)
def boxes(t,x,w,g,D):
  """weighted mean depth (-x) in box width D centred on grid g; returns depth, ivar, coverage-limited"""
  n=len(t); d=np.zeros(len(g)); v=np.zeros(len(g)); a=0; b=0
  for i in range(len(g)):
    while a<n and t[a]<g[i]-D/2: a+=1
    if b<a: b=a
    while b<n and t[b]<=g[i]+D/2: b+=1
    sw=0.;sx=0.
    for k in range(a,b): sw+=w[k]; sx-=w[k]*x[k]
    if sw>0: d[i]=sx/sw; v[i]=sw
  return d,v
def ses(secs,D):
  """secs: list of (tb,xb,eb,rot). Returns grid index (int, STEP units), depth, ivar (red-noise scaled)"""
  G=[];DD=[];V=[]
  for tb,xb,eb,_ in secs:
    i0,i1=int(np.floor(tb[0]/STEP)),int(np.ceil(tb[-1]/STEP)); g=np.arange(i0,i1+1)
    d,v=boxes(tb,xb,1/eb**2,g*STEP,D); full=np.median(v[v>0]) if (v>0).any() else 1
    k=v>0.45*full; 
    if k.sum()<50: continue
    g,d,v=g[k],d[k],v[k]; s=d*np.sqrt(v)
    # red noise: global and local (~1.2 d) scatter
    b=max(1.0,mad(s)); q=((g-g[0])*STEP/1.2).astype(int); loc=np.ones(len(g))*b
    for u in np.unique(q):
      m=(q==u)
      if m.sum()>20: loc[m]=max(b,0.5*(np.percentile(np.abs(s[m]),68.3))+0.5*b)
    v=v/loc**2; s=d*np.sqrt(v); cap=5.0; d=np.clip(s,-cap,cap)/np.sqrt(v)
    G.append(g);DD.append(d);V.append(v)
  if not G: return None
  return np.concatenate(G),np.concatenate(DD),np.concatenate(V)
@nb.njit(cache=True,fastmath=True)
def fold(g,sn,v,P,stat,ph):
  """g: grid idx (units of one fold step) rel. to first; sn = d*sqrt(v); P in fold steps.
  statistic: significance without the strongest single event, rescaled by sqrt(n/(n-1)), and >=3 events"""
  mx=int(P.max())+3; n=len(g); rv=np.sqrt(v).astype(np.float32); dv=(sn*rv).astype(np.float32); vv=v.astype(np.float32); s1=sn.astype(np.float32); gf=g.astype(np.float64)+1e-3
  N=np.zeros(mx,np.float32); V=np.zeros(mx,np.float32); M=np.zeros(mx,np.float32); I=np.zeros(mx,np.int32); C=np.zeros(mx,np.int32)
  for j in range(len(P)):
    p=P[j]; ip=1/p; nb_=int(p)+1; N[:nb_+1]=0; V[:nb_+1]=0; M[:nb_+1]=-9; C[:nb_+1]=0
    for i in range(n):
      c=gf[i]*ip; b=int((c-int(c))*p); N[b]+=dv[i]; V[b]+=vv[i]; C[b]+=1
      if s1[i]>M[b]: M[b]=s1[i]; I[b]=i
    best=0.;bi=0
    for b in range(nb_):
      c=C[b]
      if c>=3 and N[b]>0:
        i=I[b]; x=N[b]-dv[i]
        if x>0:
          s=x*x/(V[b]-vv[i])*c/(c-1)
          if s>best: best=s;bi=b
    stat[j]=np.sqrt(best); ph[j]=bi
def t14(P,rho,b=0.0,k=0.08):  # days; rho in solar
  a=4.2083*(P**2*rho)**(1/3.); return P/np.pi*np.arcsin(np.minimum(1,np.sqrt((1+k)**2-b*b)/a))
def pgrid(T,rho,p0,p1,q=0.7):
  """log-uniform periods: total timing drift over the baseline T between neighbours = q durations (max error q/2 at the ends, q/4 typical)"""
  blocks=[]; P=np.geomspace(p0,p1,80); D=0.9*t14(P,rho); ix=np.array([np.argmin(np.abs(np.log(DURS/d))) for d in D])
  for k in np.unique(ix):
    m=np.nonzero(ix==k)[0]; a=P[m[0]]; b=P[min(m[-1]+1,79)]
    if b<=a: continue
    blocks.append((k,1/np.exp(np.arange(np.log(a),np.log(b),q*DURS[k]/T))))
  return blocks
@nb.njit(cache=True,fastmath=True)
def slide(g,sn,v,sec,tm,P,pc,stat,ph,step,tref):
  """stack-slide: fold every sector at a coarse period, then shift-and-add at fine periods.
  g grid time (d), sec sector index 0..ns-1, tm sector mid times, P fine periods ascending, pc coarse index edges into P"""
  ns=len(tm); n=len(g); mx=int(P.max()/step)+4
  A=np.zeros((ns,mx),np.float32); B=np.zeros((ns,mx),np.float32); C=np.zeros((ns,mx),np.float32); M=np.zeros((ns,mx),np.float32)
  a=np.zeros(mx,np.float32); b=np.zeros(mx,np.float32); c=np.zeros(mx,np.float32); m=np.zeros(mx,np.float32)
  nu=(sn*np.sqrt(v)).astype(np.float32); vv=v.astype(np.float32); s1=sn.astype(np.float32)
  for q in range(len(pc)-1):
    lo,hi=pc[q],pc[q+1]
    if hi<=lo: continue
    p0=0.5*(P[lo]+P[hi-1]); K=int(np.ceil(p0/step)); A[:,:K]=0;B[:,:K]=0;C[:,:K]=0;M[:,:K]=0
    for i in range(n):
      s=sec[i]; x=(g[i]-tm[s])/p0; k=int((x-np.floor(x))*K)
      if k>=K: k=0
      A[s,k]+=nu[i];B[s,k]+=vv[i];C[s,k]+=1
      if s1[i]>M[s,k]: M[s,k]=s1[i]
    for j in range(lo,hi):
      p=P[j]; a[:K]=0;b[:K]=0;c[:K]=0;m[:K]=0
      for s in range(ns):
        x=(tm[s]-tref)/p; h=int(np.round((x-np.floor(x))*K))%K   # sector bin k <-> global bin k+h
        r=K-h
        x1=A[s,:r];x2=B[s,:r];x3=C[s,:r];x4=M[s,:r];o1=a[h:K];o2=b[h:K];o3=c[h:K];o4=m[h:K]
        for k in range(r): o1[k]+=x1[k]; o2[k]+=x2[k]; o3[k]+=x3[k]; o4[k]=max(o4[k],x4[k])
        if h:
          x1=A[s,r:K];x2=B[s,r:K];x3=C[s,r:K];x4=M[s,r:K]
          for k in range(h): a[k]+=x1[k]; b[k]+=x2[k]; c[k]+=x3[k]; m[k]=max(m[k],x4[k])
      best=np.float32(0.);bi=0
      for k in range(K):
        if c[k]>=3:
          u=b[k]/c[k]; z=a[k]-m[k]*np.sqrt(u)
          if z>0:
            w=z*z/(b[k]-u)*c[k]/(c[k]-1)
            if w>best: best=w;bi=k
      stat[j]=np.sqrt(best); ph[j]=tref+(bi+0.5)/K*p
def search(secs,rho,p0=1.2,p1=30.,ntop=15,T=None):
  T=T or secs[-1][0][-1]-secs[0][0][0]; T=max(T,20.); res=[]; cache={k:ses(secs,DURS[k]) for k in range(len(DURS))}
  tm=np.array([0.5*(s[0][0]+s[0][-1]) for s in secs]); ed=np.array([s[0][0]-0.2 for s in secs]); tref=tm[len(tm)//2]
  for k,fr in pgrid(T,rho,p0,p1):
    r=cache[k]
    if r is None: continue
    g,d,v=r; m=2 if DURS[k]*24>=1.3 else 1
    if m==2: q=g%2==0; g,d,v=g[q],d[q],v[q]
    t=g*STEP; P=1/fr; st=np.zeros(len(P));ph=np.zeros(len(P)); sec=np.searchsorted(ed,t,side='right')-1
    dc=0.02*DURS[k]; lp=np.log(P); pc=np.searchsorted(lp,np.arange(lp[0],lp[-1]+dc,dc)); pc=np.unique(np.r_[pc,len(P)])
    slide(t,d*np.sqrt(v),v,sec.astype(np.int64),tm,P,pc.astype(np.int64),st,ph,STEP*m,tref)
    res.append((fr,st,ph,np.full(len(P),k)))
  if not res: return []
  fr,st,ep,kd=[np.concatenate(z) for z in zip(*res)]
  out=[];s=st.copy()
  for _ in range(ntop):
    i=int(np.argmax(s)); 
    if s[i]<=0: break
    out.append(refine(secs,1/fr[i],ep[i],int(kd[i]),T,cache)); out[-1]['raw']=float(st[i])
    s[np.abs(fr/fr[i]-1)<0.004]=0
  out.sort(key=lambda c:-c['stat']); return out
def evaluate(secs,P,t0,D,S=None):
  """per-transit SES list at ephemeris (uncapped ivar from ses)"""
  g,d,v=S if S is not None else ses(secs,D)
  t=g*STEP; n=np.round((t-t0)/P); dt=t-t0-n*P; E=[]
  m=np.abs(dt)<=STEP*0.75
  for e in np.unique(n[m]):
    i=np.nonzero(m&(n==e))[0]; i=i[np.argmin(np.abs(dt[i]))]; E.append((int(e),d[i],v[i]))
  return np.array(E).reshape(-1,3)
def mes(E): 
  w=E[:,2].sum(); return (E[:,1]*E[:,2]).sum()/np.sqrt(w) if w>0 else 0.
@nb.njit(cache=True,fastmath=True)
def _fine(t,dv,v,Ps,ts,tm,half):
  """direct sum at each (P,t0) using grid points within half a step; statistic w/o strongest event"""
  best=-1.;bp=0.;bt=0.
  for p in Ps:
    for t0 in ts:
      N=0.;V=0.
      for i in range(len(t)):
        x=(t[i]-t0)/p; x=(x-np.floor(x+0.5))*p
        if -half<=x<half: N+=dv[i];V+=v[i]
      if V>0 and N>0 and N*N/V>best: best=N*N/V;bp=p;bt=t0
  return np.sqrt(max(best,0)),bp,bt
def refine(secs,P,t0,k,T,cache=None):
  best=(-1,)
  for kk in {max(k-1,0),k,min(k+1,len(DURS)-1)}:
    D=DURS[kk]; S=cache[kk] if cache else ses(secs,D)
    if S is None: continue
    g,d,v=S; t=g*STEP; tm=0.5*(t[0]+t[-1]); n=round((tm-t0)/P); tc=t0+n*P  # epoch near mid-time decorrelates P,t0
    # keep only points near predicted events
    dP=0.5*D*P/T; m=np.abs((t-tc)/P-np.round((t-tc)/P))*P<1.6*D
    L=np.arange(-0.8*D,0.8*D+1e-9,STEP)
    s=_fine(t[m],(d*v)[m],v[m],np.linspace(P-2*dP,P+2*dP,13),tc+L,tm,STEP/2)
    if s[0]>best[0]: best=(s[0],s[1],s[2],kk)
  s,p,t0,kk=best; S=cache[kk] if cache else ses(secs,DURS[kk]); E=evaluate(secs,p,t0,DURS[kk],S)
  sn=E[:,1]*np.sqrt(E[:,2]); M=mes(E); i=np.argmax(sn) if len(sn) else 0
  E2=np.delete(E,i,0); dep=(E[:,1]*E[:,2]).sum()/E[:,2].sum() if len(E) else 0
  M1=float(mes(E2)) if len(E2) else 0.
  return dict(stat=M1*np.sqrt(len(E)/max(len(E)-1,1)) if len(E)>=3 else 0.,P=p,t0=t0,D=DURS[kk]*24,mes=float(M),mes1=M1,n=len(E),depth=float(dep),chi2=float((((E[:,1]-dep)**2)*E[:,2]).sum()/max(len(E)-1,1)),smax=float(sn.max()) if len(sn) else 0)
