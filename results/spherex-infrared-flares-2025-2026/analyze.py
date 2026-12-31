"""Recompute every flare measurement from the committed photometry (offline).
usage: analyze.py            writes flares.csv, passes.csv, tde2025aarm.json
       analyze.py --check    recomputes them and compares with the committed files"""
import sys,os,io,json,warnings,numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.integrate import quad
from scipy.special import gamma,zeta
warnings.filterwarnings('ignore',message='All-NaN')
D=os.path.dirname(os.path.abspath(__file__))+'/'; H,KB,C=6.62607015e-34,1.380649e-23,299792458.
CAL=pd.read_csv(D+'calibration.csv').groupby('det').ratio.median()      # raw forced flux / catalogue flux of quiet stars
PRE,POST=30.,38.                                                        # a pass: days around its first detector-5 detection
def dl(z): return C/7e4*(1+z)*quad(lambda x:1/np.sqrt(.3*(1+x)**3+.7),0,z)[0]*3.0856775814913673e22  # m, H0=70 km/s/Mpc, Om=0.3
ERR=2.                                                                  # formal errors are doubled: quiet pass pairs scatter about twice as much
def clean(T):
    """drop bad fits, then exposures more than half the pass median and 6 robust sigma away from it (detector edges, bad pixels)"""
    T=T[T.f.notna()&(T.c<1.5)]; g=(T.mjd.diff()>40).cumsum(); m=T.f.groupby(g).transform('median'); d=(T.f-m).abs(); return T[~((d>.5*m.abs())&(d>6*1.4826*d.groupby(g).transform('median')))]
def matched(T,hi,lo,col='f',nb=6):
    """flux difference between two passes at matched wavelengths; error from pixel noise plus a 3% floor per bin"""
    a,b=T[(T.mjd>=hi-PRE)&(T.mjd<=hi+POST)&T[col].notna()],T[(T.mjd>=lo-PRE)&(T.mjd<=lo+POST)&T[col].notna()]
    ed=np.linspace(T.lam.min(),T.lam.max()+1e-6,nb+1); q=[]
    for p,r in zip(ed,ed[1:]):
        u,v=a[(a.lam>=p)&(a.lam<r)],b[(b.lam>=p)&(b.lam<r)]
        if len(u) and len(v):
            m,n=u[col].median(),v[col].median(); q.append((m-n,1/((u.e.median()**2+(.03*m)**2)/len(u)+(v.e.median()**2+(.03*n)**2)/len(v)),m,n,(u.lam.median()+v.lam.median())/2))
    if len(q)<2: return dict(df=np.nan,edf=np.nan,ratio=np.nan,lam=np.nan)
    d,w,m,n,l=np.array(q).T; return dict(df=(d*w).sum()/w.sum(),edf=ERR*w.sum()**-.5,ratio=m.sum()/n.sum(),lam=(l*w).sum()/w.sum())
def firstratio(T,hi):
    """median over pointing sequences of (flux in the first exposure) / (flux in the later exposures)"""
    T=T[(T.mjd>=hi-PRE)&(T.mjd<=hi+POST)]; g=(T.mjd.diff()>.03).cumsum().values; f=T['first'].values==1; R=[]
    for q in np.unique(g):
        w=g==q
        if (w&f).any() and (w&~f).any(): R.append(T.f[w&f].median()/T.f[w&~f].median())
    return len(R),(np.median(R) if R else np.nan)
def bb(l,T): x=H*C/(l*1e-6*KB*T); return 2*H*(C/(l*1e-6))**3/C**2/np.expm1(x)
def dust(l,f,e,beta=0):
    """blackbody through the flare's excess fluxes (Jy); returns T, its 68% range (chi2 rescaled if above 1) and bolometric flux in W/m2"""
    g=np.exp(np.linspace(np.log(300),np.log(6000),1200)); M=np.array([bb(l,t)*(4./l)**beta for t in g]); A=(M*f/e**2).sum(1)/(M**2/e**2).sum(1); X=(((f-A[:,None]*M)/e)**2).sum(1); i=X.argmin(); s=max(1,X[i]/max(len(l)-2,1)); k=g[X<=X[i]+s]
    return g[i],k.min(),k.max(),A[i]*2*H/C**2*(KB*g[i]/H)**(4+beta)*(C/4e-6)**-beta*gamma(4+beta)*zeta(4+beta)*1e-26,X[i]   # integral of a (modified) blackbody, emissivity 1 at 4 um
def run():
    S=pd.read_csv(D+'sources.csv'); T0=pd.read_csv(D+'photometry.csv.gz'); W=pd.read_csv(D+'neowise.csv').groupby('name')[['w1','w2']].median(); O=[];Q=[]
    for r in S.itertuples():
        o=dict(name=r.name,cls=r.cls,z=r.z); G=T0[T0.name==r.name]; l=[];f=[];e=[]
        for d in (3,4,5,6):
            T=clean(G[G.det==d]).copy(); T[['f','e']+[f'k{i}' for i in range(1,9)]]/=CAL[d]
            m=matched(T,r.t_hi,r.t_lo); n,fr=firstratio(T,r.t_hi); K=[matched(T,r.t_hi,r.t_lo,f'k{i}')['df'] for i in range(1,9)]
            o.update({f'd{d}_excess_uJy':m['df'],f'd{d}_err':m['edf'],f'd{d}_ratio':m['ratio'],f'd{d}_first':fr,f'd{d}_nfirst':n,f'd{d}_control_median_uJy':np.nanmedian(np.abs(K)),f'd{d}_control_max_uJy':np.nanmax(np.abs(K))}); 
            if m['df']==m['df']: l.append(m['lam']); f.append(m['df']); e.append(np.hypot(m['edf'],.05*abs(m['df'])))
            for k,p in T.groupby((T.mjd.diff()>40).cumsum()): Q.append(dict(name=r.name,det=d,mjd0=p.mjd.min(),mjd1=p.mjd.max(),n=len(p),flux_uJy=p.f.median(),err_uJy=max(1.2533*1.4826*np.median(abs(p.f-p.f.median())),p.e.median())/np.sqrt(len(p)) if len(p)>1 else p.e.median()))
        F=[o[f'd{d}_first'] for d in (4,5,6)]; o['first_ok']=all(not x==x or .7<=x<=1.4 for x in F); o['control_ok']=all(o[f'd{d}_control_median_uJy']<=.25*o[f'd{d}_excess_uJy'] for d in (5,6)); o['pass']=o['first_ok'] and o['control_ok']
        if o['pass']:
            l,f,e=map(np.array,(l,f,e)); t,a,b,F,x=dust(l,f*1e-6,e*1e-6); o.update(T_K=t,T_lo=a,T_hi=b,chi2=x,ndet=len(l))
            if r.z==r.z: q=4*np.pi*dl(r.z)**2; o.update(dL_Mpc=dl(r.z)/3.0856775814913673e22,T_rest_K=t*(1+r.z),L_bb_erg_s=F*q*1e7,nuLnu_4um_erg_s=o['d5_excess_uJy']*1e-32*C/(4.1e-6)*q*1e7)
        b1,b2=309.54e6*10**(-.4*W.w1[r.name]),171.787e6*10**(-.4*W.w2[r.name]); k=np.log(4.1/3.3526)/np.log(4.6028/3.3526); o['wise_4um_uJy']=b1**(1-k)*b2**k   # median NEOWISE flux 2014-2024, interpolated to 4.1 um
        p=[q for q in Q if q['name']==r.name and q['det']==5 and q['n']>=5]; o['peak_over_wise']=max(q['flux_uJy'] for q in p)/o['wise_4um_uJy']; o['last_over_wise']=p[-1]['flux_uJy']/o['wise_4um_uJy']; o['faintest_over_wise']=min(q['flux_uJy'] for q in p)/o['wise_4um_uJy']; o['peak_over_faintest']=o['peak_over_wise']/o['faintest_over_wise']; o['w1_w2']=W.w1[r.name]-W.w2[r.name]
        O.append(o)
    return pd.DataFrame(O),pd.DataFrame(Q)
def aarm():
    """TDE 2025aarm: excess over the pass before the flare, dust fit, and the flux implied by the published dust component"""
    G=pd.read_csv(D+'photometry.csv.gz'); G=G[G.name=='WISEA J043212.40-052239.7']; q=4*np.pi*dl(.01368)**2; R=[]
    for hi in (61083.,61269.9):
        o={}; l=[];f=[];e=[]
        for d in (3,4,5,6):
            T=clean(G[G.det==d]).copy(); T[['f','e']]/=CAL[d]; m=matched(T,hi,60909.5); a=T[(T.mjd>=hi-PRE)&(T.mjd<=hi+POST)]; p=1.01368*1e36*10**.03/q*np.pi*bb(m['lam']/1.01368,560.)/(5.670374419e-8*560.**4)*1e32
            o[f'd{d}']=dict(wavelength_um=round(m['lam'],3),excess_mJy=round(m['df']/1e3,3),error_mJy=round(m['edf']/1e3,3),published_model_mJy=round(p/1e3,2),mjd_first=round(a.mjd.min(),1),mjd_last=round(a.mjd.max(),1),days_after_peak=[round(a.mjd.min()-61008.4),round(a.mjd.max()-61008.4)]); l.append(m['lam']); f.append(m['df']*1e-6); e.append(np.hypot(m['edf'],.05*m['df'])*1e-6)
        t=dust(*map(np.array,(l,f,e))); o['with_grain_emissivity']={str(b):dict(T_K=round(u[0]),L_erg_s=float('%.3g'%(u[3]*q*1e7))) for b in (1,1.5,2) for u in [dust(*map(np.array,(l,f,e)),b)]}; o.update(T_K=round(t[0]),T_lo=round(t[1]),T_hi=round(t[2]),L_erg_s=float('%.3g'%(t[3]*q*1e7)),chi2=round(t[4],2)); R.append(o)
    return dict(peak_mjd=61008.4,distance_Mpc=round(dl(.01368)/3.0856775814913673e22,1),published=dict(source='arXiv:2612.02412',T_K=560,log10_L_erg_s=43.03,log10_L_error=.13,phase_days_rest=96,spectrum_mjd=61105.5),passes=R)
fmt=lambda T:T.to_csv(index=False,float_format='%.5g')
if __name__=='__main__':
    A,Q=run(); Q[['mjd0','mjd1']]=Q[['mjd0','mjd1']].round(2).astype(str)
    J=json.dumps(aarm(),indent=1)+'\n'
    if '--check' in sys.argv:
        ok=json.loads(J)==json.load(open(D+'tde2025aarm.json')); print('tde2025aarm.json','reproduced' if ok else 'DIFFERS')
        for n,T in (('flares.csv',A),('passes.csv',Q)):
            a,b=pd.read_csv(io.StringIO(fmt(T))),pd.read_csv(D+n); same=list(a)==list(b) and len(a)==len(b) and all((np.isclose(a[c],b[c],rtol=2e-4,atol=1e-9,equal_nan=True).all() if a[c].dtype.kind in 'fi' else (a[c].fillna('')==b[c].fillna('')).all()) for c in a); print(n,'reproduced' if same else 'DIFFERS'); ok&=same
        sys.exit(not ok)
    open(D+'tde2025aarm.json','w').write(J); open(D+'flares.csv','w').write(fmt(A)); open(D+'passes.csv','w').write(fmt(Q)); print(len(A),A['pass'].sum())
