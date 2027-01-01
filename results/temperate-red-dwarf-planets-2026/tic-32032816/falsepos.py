"""False-positive probability in the manner of TRICERATOPS (Giacalone et al. 2021) and VESPA (Morton 2012), written from their descriptions.
Each explanation j gets  Z_j = mean over random draws of rate_j * L(folded light curve, odd/even depths, second eclipse | draw),  rate = expected number per star per ln(period).
    python falsepos.py      reads falsepos_inputs.json (folded light curves, offline), writes falsepos.json, a minute or two; the candidate gets every variant, the two controls two
First version: a single run gave the candidate 1e-8. That was wrong. A reviewer without our conclusions audited the code and found it too optimistic: it counted planets on OTHER stars as
success, used circular orbits only, and looked for a second eclipse only half an orbit away. This is the corrected version; `on=` switches each correction. review/audit.md
Assumptions, all rough: planets 0.1 per star per lnP per lnR to 2 Re, falling as R^-2 to 4 Re, rare beyond; eccentricity half-normal 0.2; 27% of M dwarfs have a stellar companion,
log-normal in separation (20 au, 1.16 dex), hidden inside 0.7 arcsec; close stellar companions 0.8% per lnP, three times that in triples; field-star density from Gaia DR3; noise 1.2 x white.
Gaia's normal velocity scatter and brightness are NOT used here, so close binaries are if anything overcounted. Instrument faults are not in the sum: quote nothing below 1 in 100."""
import os,json; H=os.path.dirname(os.path.abspath(__file__))+'/'
import numpy as np,pandas as pd
from math import erf
from concurrent.futures import ProcessPoolExecutor
U1,U2=.25,.30; G0=4.2074; REJ=.009168
def lc(h,P,k,b,aR,ex):
  """box-smeared transit of radius ratio k on a limb-darkened star; arrays over samples, h in hours -> (samples,bins) depth"""
  o=0; N=5
  for j in range(N):
    x=(h[None,:]+ex*((j+.5)/N-.5))/24/P*2*np.pi; z=np.hypot(aR[:,None]*np.sin(x),b[:,None]); K=k[:,None]; z=np.maximum(z,1e-6)
    c1=np.clip((z*z+K*K-1)/(2*z*K),-1,1); c2=np.clip((z*z+1-K*K)/(2*z),-1,1); q=np.clip((-z+K+1)*(z+K-1)*(z-K+1)*(z+K+1),0,None); A=(K*K*np.arccos(c1)+np.arccos(c2)-.5*np.sqrt(q))/np.pi
    A=np.where(z>=1+K,0,np.where(z<=np.abs(1-K),np.minimum(K,1)**2,A)); r=np.where(z<=1-K,z,np.clip((1+np.maximum(z-K,0))/2,0,.999)); m=np.sqrt(1-np.clip(r,0,.999)**2); I=(1-U1*(1-m)-U2*(1-m)**2)/(1-U1/3-U2/6); o=o+np.minimum(A*np.where(K>=.6,1,I),1)/N
  return o
T_=pd.read_csv(H+'../targets.csv.gz'); _=T_.assign(MT=T_.Tmag+5*np.log10(T_.plx/100)).sort_values('M'); _m=_.groupby(pd.qcut(_.M,40))[['M','R','MT']].median(); MM,RR,TT=np.r_[.075,_m.M,.7,.8,1.,1.2],np.r_[.10,_m.R,.68,.77,1.,1.3],np.r_[12.8,_m.MT,6.6,5.6,4.2,3.2]
rad=lambda m:np.interp(m,MM,RR); tm=lambda m:np.interp(m,MM,TT)
ALL=('near','ecc','secphase','light','double','field','hostrate','ebrate','noise','planetrate')
def run(r,P,FD,near,Sph,on=ALL,N=80000,seed=5,npl=None,feb=None,fb=.27,rho_field=0.,noise=1.2,esig=.2):
  rng=np.random.default_rng(seed); h,y,s,ex,od,oe,sec,esec=FD; on=set(on); inf=noise if 'noise' in on else 1.; s,oe,esec=s*inf,oe*inf,esec*inf
  npl=npl or (.1 if 'planetrate' in on else .3); feb0=feb or (.008 if 'ebrate' in on else .004); triple=3. if 'ebrate' in on else 1.
  rho=r.M/r.R**3*np.exp(rng.normal(0,.12,N)); Z={}; E2={}
  def ecc(sig):
    if 'ecc' not in on: return np.ones(N),np.ones(N)
    e=np.abs(rng.normal(0,sig,N)); e=np.where(e>.9,.9*rng.random(N),e); w=rng.uniform(0,2*np.pi,N); return (1+e*np.sin(w))/np.sqrt(1-e*e),(1+e*np.sin(w))/(1-e*e)
  def like(k,b,aR,dil,d2=None,double=False,Pm=P,lr=0):
    L=np.empty(len(k)); w=1/s**2
    for a in range(0,len(k),20000):
      i=slice(a,a+20000); m=lc(h,Pm,k[i],b[i],aR[i],ex)*dil[i][:,None]; pk=m.max(1); d=None if d2 is None else np.minimum(d2[i],1)
      if double and 'double' in on: m=m*(.5*(1+d/np.maximum(pk,1e-9)))[:,None]
      c=((y-m)*w).sum(1)/w.sum(); l=-.5*(((y-m-c[:,None])**2)*w).sum(1)
      if d is not None and not double:
        half=-.5*((sec-d)/esec)**2+.5*(sec/esec)**2
        if 'secphase' in on:   # half the binaries circular (secondary at phase .5), half eccentric: any phase, or lost in a gap never
          q=Sph[(Sph[:,0]>.15)&(Sph[:,0]<.85)]; e=q[:,2]*inf; u=-.5*((q[:,1]-d[:,None])/e)**2+.5*(q[:,1]/e)**2; mm=u.max(1); half=np.logaddexp(np.log(.5)+half,np.log(.5)+mm+np.log(np.exp(u-mm[:,None]).mean(1)))
        l+=half
      if double:
        sg=np.hypot(*oe); df=od[0]-od[1]; D=np.abs(pk-d)
        if 'double' in on: D=D*.8; l+=np.logaddexp(-.5*((df-D)/sg)**2,-.5*((df+D)/sg)**2)-np.log(2)+.5*(df/sg)**2
        else: l+=-.5*((np.abs(df)-D)/sg)**2+.5*(df/sg)**2
      L[i]=l
    return L
  L0=-.5*((y-np.average(y,weights=1/s**2))**2/s**2).sum()
  def put(nm,L): v=L-L0; m=v.max(); Z[nm]=float(np.exp(np.clip(m,-700,690))*np.mean(np.exp(v-m))); E2[nm]=float(np.exp(v-m).sum()**2/np.exp(2*(v-m)).sum())
  def planet(M,R,dil,nm,rate):
    Rp=np.exp(rng.uniform(np.log(.5),np.log(20),N)); w=np.where(Rp<2,1,np.where(Rp<4,(Rp/2)**-2.,.02*(.3/npl if 'planetrate' in on else 1)))*np.log(40); k=Rp*REJ/R; g,t=ecc(esig); aR=G0*(M/R**3*P*P)**(1/3); b=rng.uniform(0,1,N)*(1+k); put(nm,like(k,b,aR*g,dil)+np.log(np.maximum(rate*npl*w*(1+k)/aR*t,1e-300)))
  def binary(M,R,dil,nm,rate,fx=None,blend=True):
    """fx = light of the eclipsed star alone relative to the rest (when given, the companion's own light is added to the total)"""
    q=rng.uniform(0,1,N); m2=np.maximum(q*M,.02); bd=m2<.075; R2=np.where(bd,.10,rad(m2)); k=R2/R; f2=np.where(bd,0,10**(-.4*(tm(m2)-tm(M)))); s1=dil/(1+f2)
    if fx is not None and 'light' in on: s1=fx/(1+fx*(1+f2))
    g,t=ecc(.3); aR=G0*((M+m2)/R**3*P*P)**(1/3); b=rng.uniform(0,1,N)*(1+k); ov=np.minimum(lc(np.zeros(1),P,k,b,aR,ex)[:,0],1); sb=f2/np.maximum(k*k,1e-4)
    put(nm,like(k,b,aR*g,s1,d2=s1*ov*np.minimum(sb,1.2))+np.log(rate*feb0*np.where(bd,.05,1.)*(1+k)/aR*t))
    P2=2*P; lo=.3 if 'double' in on else .7; q=rng.uniform(lo,1,N); m2=q*M; R2=rad(m2); k=R2/R; f2=10**(-.4*(tm(m2)-tm(M))); s1=dil/(1+f2)
    if fx is not None and 'light' in on: s1=fx/(1+fx*(1+f2))
    g,t=ecc(.1); aR=G0*((M+m2)/R**3*P2*P2)**(1/3); b=rng.uniform(0,1,N)*(1+k); ov=np.minimum(lc(np.zeros(1),P2,k,b,aR,ex)[:,0],1)
    put(nm+' at twice the period',like(k,b,aR*g,s1,d2=s1*ov*f2/k**2,double=True,Pm=P2)+np.log(rate*(1-lo)*feb0*(1+k)/aR*t))
  one=np.ones(N); M0=r.M*one; R0=(r.M/rho)**(1/3); hid=.5*(1+erf((np.log10(.7e3/r.plx/20))/1.16/2**.5)); p0=near[0]['poslike'] if 'near' in on else 1.
  planet(M0,R0,one,'planet on the star',p0*((1-fb*hid) if 'hostrate' in on else 1)); binary(M0,R0,one,'star or brown dwarf eclipsing the star',p0)
  q=rng.uniform(.3,1,N); mc=np.maximum(q*r.M,.075); fc=10**(-.4*(tm(mc)-tm(r.M*one))); dc=fc/(1+fc)
  planet(M0,R0,1/(1+fc),'planet on the star, unseen companion',p0*fb*hid); planet(mc,rad(mc),dc,'planet on an unseen companion',p0*fb*hid); binary(mc,rad(mc),dc,'eclipsing pair as unseen companion',p0*fb*hid*triple,fx=fc)
  v=np.linspace(0,6.5,200); pv=10**(.25*v); pv/=pv.sum(); df=rng.choice(v,N,p=pv); fd=10**(-.4*df); mf=rng.uniform(.25,1.1,N); Rf=rad(mf); nf=rho_field*np.pi*1.5**2
  if 'field' in on: ev=rng.random(N)<.2; Rf=np.where(ev,Rf*np.exp(rng.uniform(0,np.log(4),N)),Rf); nf=rho_field*np.pi*np.where(df>3,2.5,1.5)**2
  planet(mf,Rf,fd/(1+fd),'planet on a hidden field star',np.maximum(p0*nf,1e-300)); binary(mf,Rf,fd/(1+fd),'hidden field eclipsing pair',np.maximum(p0*nf,1e-300),fx=fd)
  if 'near' in on:
    for a in near[1:]:
      sh=a['ratio']*a['cap_prf']*one; w=max(a['poslike'],1e-30); nm='%.1f arcsec away'%a['sep']; planet(mf,Rf,sh,'planet on star '+nm,w); binary(mf,Rf,sh,'eclipse of star '+nm,w)
  tot=sum(Z.values()); host=Z['planet on the star']+Z['planet on the star, unseen companion']; sysp=host+Z['planet on an unseen companion']
  return dict(not_a_planet_of_this_star=1-host/tot,not_a_planet_in_this_system=1-sysp/tot,shares={a:v/tot for a,v in sorted(Z.items(),key=lambda x:-x[1])},smallest_effective_sample=min(E2[a] for a in Z if Z[a]/tot>.01))
def job(a):
  i,nm,kw=a; x=json.load(open(H+'falsepos_inputs.json'))[i]; A=lambda k:np.array(x[k]); FD=(A('hours'),A('depth'),A('err'),x['exposure_h'],A('odd_even'),A('odd_even_err'),x['half_phase'],x['half_phase_err'])
  return i,nm,run(T_.set_index('ID',drop=False).loc[x['ID']],x['P'],FD,x['neighbours'],A('other_phases'),rho_field=x['rho_field'],**kw)
if __name__=='__main__':
  X=json.load(open(H+'falsepos_inputs.json')); V={'adopted':{},'other random draws':dict(seed=9),'planets ten times rarer':dict(npl=.01),'close binaries three times commoner':dict(feb=.024),'noise 1.5 times white':dict(noise=1.5),'all three':dict(npl=.01,feb=.024,noise=1.5)}
  with ProcessPoolExecutor(4) as ex: R=list(ex.map(job,[(i,n,k) for i in range(len(X)) for n,k in V.items() if i==0 or n in('adopted','all three')]))
  O=[dict(ID=x['ID'],label=x['label'],runs={n:{k:({a:float('%.2g'%b) for a,b in v.items()} if isinstance(v,dict) else float('%.3g'%v)) for k,v in r.items()} for j,n,r in R if j==i}) for i,x in enumerate(X)]; json.dump(O,open(H+'falsepos.json','w'),indent=1)
  for o in O: print(o['ID'],o['label'],{n:(r['not_a_planet_of_this_star'],r['not_a_planet_in_this_system'],round(r['smallest_effective_sample'])) for n,r in o['runs'].items()})
