import numpy as np, pandas as pd, json, os, sys
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import minimize
from multiprocessing import Pool
B='/home/user/review/'; G=6.674e-8
def mad(x): return 1.4826*np.median(np.abs(x-np.median(x)))
def ph(t,t0,P): return ((t-t0)/P+0.5)%1-0.5
def wm(f,w): return (f*w).sum()/w.sum(), 1/np.sqrt(w.sum())
def load(c,n):
    d=pd.read_csv(f'{B}cases/{c}/{n}.csv').dropna()
    d=d[np.isfinite(d.flux)&(d.err>0)].copy()
    for s,g in d.groupby('sector'):
        r=max(1,mad(g.flux.values)/np.median(g.err)); d.loc[g.index,'err']=g.err*r
    d['w']=1/d.err**2
    m=mad(d.flux.values/d.err.values); z=(d.flux-1)/d.err
    return d[(z<4)&(z>-25)]
def boxscan(t,f,w,t0,P,h,n=None):
    """depth of box centred at each phase vs local baseline"""
    n=n or int(min(3000,max(100,P*24/h*4))); out=np.zeros((n,2)); p=ph(t,t0,P)
    o=np.argsort(p); p=p[o]; fw=np.r_[0,np.cumsum((f*w)[o])]; W=np.r_[0,np.cumsum(w[o])]
    M=fw[-1]/W[-1]; hw=h/48/P
    for i in range(n):
        c=i/n; c=c-1 if c>=.5 else c
        a=b=0
        for s in (-1,0,1):
            l,r=np.searchsorted(p,[c-hw+s,c+hw+s]); a+=fw[r]-fw[l]; b+=W[r]-W[l]
        out[i]=(M-a/b,1/np.sqrt(b)) if b>0 else (np.nan,np.nan)
    return np.arange(n)/n,out
# transit model
mu=np.linspace(0,1,1)
rg=np.linspace(0,1,201); rc=(rg[1:]+rg[:-1])/2; ar=np.pi*(rg[1:]**2-rg[:-1]**2)
def ld(r,u1=.25,u2=.3): m=np.sqrt(np.clip(1-r*r,0,1)); return 1-u1*(1-m)-u2*(1-m)**2
I=ld(rc); Ftot=(I*ar).sum()
def tr(z,k):
    z=np.abs(z)[:,None]; r=rc[None]
    with np.errstate(all='ignore'):
        ca=(z*z+r*r-k*k)/(2*z*r)
    fr=np.arccos(np.clip(np.where(np.isfinite(ca),ca,np.where(r<k,-1,1)),-1,1))/np.pi
    return 1-(fr*ar*I).sum(1)/Ftot
def model(dt,P,k,b,aR,exp):
    g=np.linspace(-.75,.75,301)*max(.1,P/np.pi/aR*1.6)
    z=np.sqrt((aR*np.sin(2*np.pi*g/P))**2+(b*np.cos(2*np.pi*g/P))**2)
    m=tr(z,k); off=(np.arange(5)-2)/5*exp; 
    return np.mean([np.interp(dt+o,g,m,left=1,right=1) for o in off],0)
def run(c):
    J=json.load(open(f'{B}cases/{c}/case.json')); P0,t0,h,T=J['period_d'],J['mid_dip_btjd'],J['box_h'],J['tess_mag']
    R,M=J['star_radius_sun'],J['star_mass_sun']; out=[]; pr=lambda *a: out.append(' '.join(map(str,a)))
    res=dict(case=c); D={n:load(c,n) for n in('tess_psf','tess_aperture')}
    aR=(G*M*1.989e33*(P0*86400)**2/4/np.pi**2)**(1/3)/(R*6.957e10)
    tmax=P0/np.pi*np.arcsin(1/aR)*24
    pr(f'==== {c} P={P0} T={T} R*={R} a/R={aR:.1f} ruwe={J["gaia_ruwe"]} box={h}h maxdur(k=0,.2)={tmax:.2f},{1.2*tmax:.2f}h')
    d=D['tess_psf']; P=P0
    # refine P,t0
    span=(d.btjd.max()-d.btjd.min()); best=None
    t,f,w=d.btjd.values,d.flux.values,d.w.values
    for dP in np.linspace(-1,1,81)*h/24/(span/P0):
        for dt in np.linspace(-.5,.5,11)*h/24:
            p=np.abs(ph(t,t0+dt,P0+dP))*(P0+dP)*24<h/2
            if p.sum()<3: continue
            m,e=wm(f[p],w[p]); s=(1-m)/e
            if best is None or s>best[0]: best=(s,dP,dt)
    pr(f' refine: snr {best[0]:.1f} dP={best[1]:+.6f} dt={best[2]*24:+.2f}h (phase drift over span {best[1]*span/P0*24:+.2f}h)')
    dur=h
    for n,d in D.items():
        t,f,w=d.btjd.values,d.flux.values,d.w.values
        g,o=boxscan(t,f,w,t0,P0,h); z=o[:,0]/o[:,1]; far=(np.minimum(g,1-g)*P0*24>1.2*h)
        red=max(1,mad(z[far&np.isfinite(z)])); i2=np.nanargmax(np.where(far,z,-99)); ih=len(g)//2
        # other-P bootstrap: depth by event
        k=np.round((t-t0)/P0).astype(int); dtm=(t-t0-k*P0)*24; inn=np.abs(dtm)<h/2; oot=(np.abs(dtm)>h)&(np.abs(dtm)<max(4*h,6))
        ev=[]
        for kk in np.unique(k[inn]):
            a=inn&(k==kk); b=oot&(k==kk)
            if b.sum()<6: continue
            m,e=wm(f[a],w[a]); m2,e2=wm(f[b],w[b]); ev.append((kk,d.sector.values[a][0],m2-m,np.hypot(e,e2)))
        ev=np.array(ev); W=1/ev[:,3]**2; dep=(ev[:,2]*W).sum()/W.sum(); e=1/np.sqrt(W.sum()); chi=((ev[:,2]-dep)**2*W).sum()
        ez=ev[:,2]/ev[:,3]
        pr(f' [{n[5:]}] depth={dep*100:.2f}±{e*100:.2f}% snr={dep/e:.1f} boxsnr={z[0]:.1f} red={red:.2f} -> {z[0]/red:.1f}; N ev={len(ev)} chi2={chi:.0f}; max single z={ez.max():.1f}; frac pos={np.mean(ez>0):.2f}; lrg={np.sort(ez)[::-1][:5].round(1)}')
        S=[]
        for s in np.unique(ev[:,1]):
            q=ev[:,1]==s; S.append(f'S{int(s)}:{(ev[q,2]*W[q]).sum()/W[q].sum()*100:.1f}±{100/np.sqrt(W[q].sum()):.1f}({q.sum()})')
        pr('   sectors '+' '.join(S))
        L=lambda q:(f'{(ev[q,2]*W[q]).sum()/W[q].sum()*100:.2f}±{100/np.sqrt(W[q].sum()):.2f}' if q.any() else 'none')
        old=ev[:,1]<56; pr(f'   early(<56) {L(old)} new(>=56) {L(~old)} | even {L(ev[:,0]%2==0)} odd {L(ev[:,0]%2==1)} | sec@0.5 {o[ih,0]*100:.2f}±{o[ih,1]*100*red:.2f} | strongest other dip ph={g[i2]:.3f} {o[i2,0]*100:.2f}% z={z[i2]/red:.1f} (N indep~{P0*24/h:.0f})')
        res[n]=(dep,e,z[0]/red)
        if n=='tess_psf': Dz=(g,o,red); res['tess_red']=red; res['dep'],res['edep']=dep,e
    # transit fit w/ stellar density, psf
    d=D['tess_psf']; t,f,w=d.btjd.values,d.flux.values,d.w.values; dtm=ph(t,t0,P0)*P0; q=np.abs(dtm)<max(5*h/24,.25)
    q&=np.abs(ph(t,t0,P0))<.3
    ss=d.sector.values[q]; dtq,fq,wq=dtm[q],f[q],w[q]; L=ss<=26; best=None;  tab={}
    flat=((fq-wm(fq,wq)[0])**2*wq).sum()
    for b in np.r_[np.arange(0,1.0,.1),1,1.05,1.1,1.2]:
        bb=None
        for k in np.r_[.05:.5:.01]:
            if b>=1+k: continue
            for sh in np.linspace(-.3,.3,7)*h/24:
                m=np.empty(len(dtq)); 
                for sel,ex in((L,30/1440),(~L,10/1440)):
                    if sel.any(): m[sel]=model(dtq[sel]-sh,P0,k,b,aR,ex)
                # free baseline
                r=fq-m; r0=wm(r,wq)[0]; c2=((r-r0)**2*wq).sum()
                if bb is None or c2<bb[0]: bb=(c2,k,b,sh)
        tab[b]=bb
        if best is None or bb[0]<best[0]: best=bb
    # free trapezoid
    bt=None
    for D1 in np.linspace(.2,3,29)*h:
        for fl in (0,.3,.6,.9):
            for sh in np.linspace(-.3,.3,7)*h:
                x=np.abs(dtq*24-sh); s=np.clip((D1/2-x)/(D1/2*(1-fl)),0,1)
                sw=wq.sum(); sm=(s*wq).sum()/sw; fm=(fq*wq).sum()/sw; A=((s-sm)*(fq-fm)*wq).sum()/max(1e-9,((s-sm)**2*wq).sum())
                c2=((fq-fm-A*(s-sm))**2*wq).sum()
                if bt is None or c2<bt[0]: bt=(c2,D1,fl,-A,sh)
    RJ=R*9.731
    pr(f' transit fit: dchi2={flat-best[0]:.1f} k={best[1]:.2f} b={best[2]:.2f} R={best[1]*RJ:.2f}RJ shift={best[3]*24:+.2f}h | dchi2 rel best by b: '+' '.join(f'{b:.1f}:{v[0]-best[0]:.1f}(R{v[1]*RJ:.2f})' for b,v in tab.items()))
    pr(f' trapezoid: dchi2={flat-bt[0]:.1f} dur={bt[1]:.2f}h flat={bt[2]} depth={bt[3]*100:.1f}% shift={bt[4]:+.2f}h ; red chi2={best[0]/len(dtq):.2f}')
    rok=[v[1]*RJ for v in tab.values() if v[0]-best[0]<4]; res['R']=(best[1]*RJ,min(rok),max(rok)); pr(f' R range (dchi2<4) {min(rok):.2f}-{max(rok):.2f}; sqrt(depth) R={np.sqrt(max(res["dep"],0))*RJ:.2f}')
    # images
    zf=np.load(f'{B}cases/{c}/lost_light.npz',allow_pickle=False); im,iv,sx,sy,A=[zf[k] for k in('image','ivar','star_x','star_y','sky_to_pixel')]
    nb=pd.read_csv(f'{B}cases/{c}/neighbours.csv'); yy,xx=np.mgrid[:9,:9]
    from scipy.special import erf
    def psf(x,y,s): 
        gx=.5*(erf((xx+.5-x)/s/2**.5)-erf((xx-.5-x)/s/2**.5)); gy=.5*(erf((yy+.5-y)/s/2**.5)-erf((yy-.5-y)/s/2**.5)); return gx*gy
    def chi(e,n,s,det=False):
        """common e-/s per sector? use common amplitude"""
        num=den=0; c0=0; per=[]
        for i in range(len(im)):
            ok=np.isfinite(im[i])&np.isfinite(iv[i])&(iv[i]>0)&(np.hypot(xx-sx[i],yy-sy[i])<3.2)
            if ok.sum()<9: per.append((np.nan,np.nan)); continue
            dx,dy=A[i]@np.array([e,n]); p=psf(sx[i]+dx,sy[i]+dy,s)[ok]; d_=im[i][ok]; w_=iv[i][ok]
            # free background constant
            W_=w_.sum(); p=p-(p*w_).sum()/W_; d_=d_-(d_*w_).sum()/W_
            num+=(p*d_*w_).sum(); den+=(p*p*w_).sum(); c0+=(d_*d_*w_).sum(); per.append(((p*d_*w_).sum()/(p*p*w_).sum(),(p*p*w_).sum()**-.5))
        return c0-num**2/den, num/den, den**-.5, c0, per
    sg=min((.45,.55,.65,.75,.85,.95),key=lambda s:chi(0,0,s)[0]); c2,a,ea,c0,per=chi(0,0,sg)
    npx=sum((np.isfinite(im[i])&(iv[i]>0)&(np.hypot(xx-sx[i],yy-sy[i])<3.2)).sum() for i in range(len(im)))
    ft=10**(-.4*(T-20.44)); rc2=max(1,c2/npx)
    r0=minimize(lambda v:chi(v[0],v[1],sg)[0] if chi(v[0],v[1],sg)[1]>0 else 1e9,[0,0],method='Nelder-Mead')
    bestg=min(((chi(e,n,sg)[0] if chi(e,n,sg)[1]>0 else 1e9),e,n) for e in range(-40,41,5) for n in range(-40,41,5))
    r1=minimize(lambda v:chi(v[0],v[1],sg)[0] if chi(v[0],v[1],sg)[1]>0 else 1e9,bestg[1:],method='Nelder-Mead'); rb=min((r0,r1),key=lambda r:r.fun)
    H=np.zeros((2,2)); s_=4.
    F=lambda e,n:chi(rb.x[0]+e,rb.x[1]+n,sg)[0]/rc2
    H[0,0]=(F(s_,0)+F(-s_,0)-2*F(0,0))/s_**2; H[1,1]=(F(0,s_)+F(0,-s_)-2*F(0,0))/s_**2; er=np.sqrt(2/np.abs(np.diag(H)))
    pr(f' image: n={len(im)} sig={sg} lost at target={a:.2f}±{ea*rc2**.5:.2f} e/s ({a/ea/rc2**.5:.1f}σ) => depth {a/ft*100:.1f}% of target flux {ft:.0f}; chi2/npx={c2/npx:.2f}; centroid E={rb.x[0]:+.1f}±{er[0]:.1f} N={rb.x[1]:+.1f}±{er[1]:.1f}"; dchi2(target-best)={(c2-rb.fun)/rc2:.1f}')
    pr('   per sector lost: '+' '.join(f'{x[0]/ft*100:.1f}±{x[1]/ft*100:.1f}' for x in per))
    res['img']=(a/ea/rc2**.5,(c2-rb.fun)/rc2)
    for _,x in nb.iterrows():
        if x.sep<.5: continue
        cc=chi(x.east,x.north,sg); fn=10**(-.4*(x.tess_mag-20.44)); need=cc[1]/fn
        if fn*1.0>.2*res['dep']*ft: pr(f'   nb sep={x.sep:.1f} ({x.east:+.1f},{x.north:+.1f}) T={x.tess_mag:.2f} needs depth {need*100:.0f}% ; max mimic={fn/ft*100:.1f}% ; dchi2(nb-target)={(cc[0]-c2)/rc2:+.1f}')
    # ground
    gr=pd.read_csv(f'{B}cases/{c}/ground.csv'); fig,ax=plt.subplots(2,3,figsize=(17,9)); gs={}
    dursel=min(bt[1],1.25*tmax,h*1.5)
    if len(gr):
        for (o,fl),g in gr.groupby(['object','filter']):
            m=np.median(g.flux); r=max(1,mad(g.flux/g.err)); gr.loc[g.index,'flux']=g.flux/m; gr.loc[g.index,'err']=g.err/m*r
        gr['h']=ph(gr.btjd.values,t0,P0)*P0*24; gr['n']=np.round((gr.btjd-t0)/P0).astype(int)
        us=gr.groupby('object').sep.median().sort_values(); lab={}; cl=0; last=None
        for ob,sv in us.items():
            if last is not None and sv-last>.7: cl+=1
            lab[ob]=cl; last=sv
        gr['cl']=gr.object.map(lab)
        gx=np.linspace(-6*h,6*h,2001); tm=1-model(gx/24-best[3],P0,best[1],best[2],aR,1/1440/10)
        for cc_,g in gr.groupby('cl'):
            g=g[np.abs(g.flux-1)<np.maximum(6*g.err,.5)]; sep=g.sep.median()
            for fl,x in list(g.groupby('filter'))+[('all',g)]:
                x=x.copy(); w_=1/x.err.values**2; wI=w_
                def amp(shift,X=x,w_=w_):
                    hh=(X.h.values-shift+P0*12)%(P0*24)-P0*12; T_=np.interp(hh,gx,tm,left=0,right=0); y=X.flux.values
                    if (T_>.5*tm.max()).sum()<1: return np.nan,np.nan
                    ou=T_==0; b0=wm(y[ou],w_[ou])[0]; return ((b0-y)*T_*w_).sum()/(T_*T_*w_).sum(),1/np.sqrt((T_*T_*w_).sum())
                A0,eA=amp(0)
                Ti=np.interp(x.h.values,gx,tm,left=0,right=0); ins=Ti>.5*tm.max()
                # ellipsoidal/reflection sinusoids out of dip
                oo=Ti==0; sn=[]
                for PP in (P0,P0/2,2*P0):
                    a_=2*np.pi*(x.btjd.values[oo]-t0)/PP; AA=np.c_[np.ones(oo.sum()),np.cos(a_),np.sin(a_)]; C=np.linalg.inv((AA.T*w_[oo])@AA); q_=C@(AA.T@(w_[oo]*x.flux.values[oo])); sn.append(f'{q_[1]*100:+.1f}/{q_[2]*100:+.1f}±{C[1,1]**.5*100:.1f}')
                if not np.isfinite(A0): pr(f'   ZTF c{cc_} sep={sep:.1f} {fl} n={len(x)} none in dip (min|h|={np.abs(x.h).min():.2f}); sin P,P/2,2P: {sn}'); continue
                shs=np.arange(1.3*max(h,bt[1]),P0*24-1.3*max(h,bt[1]),h/3); Z=np.array([amp(q) for q in shs]); zz=Z[:,0]/Z[:,1]; fi=np.isfinite(zz); rd=max(1,np.sqrt(np.mean(np.clip(zz[fi],-5,5)**2))) if fi.sum()>10 else 1
                hf=amp(P0*12); nn=x.n[ins].nunique(); nd=[wm(x.flux.values[ins&(x.n==k)],w_[ins&(x.n==k)])[0] for k in np.unique(x.n[ins])]
                jk=''
                if nn>1:
                    k0=max(np.unique(x.n[ins]),key=lambda k:w_[ins&(x.n==k)].sum()*max(0,1-wm(x.flux.values[ins&(x.n==k)],w_[ins&(x.n==k)])[0])); y=x[~(ins&(x.n==k0))]; j=amp(0,y,1/y.err.values**2); jk=f'; drop-best-night A={j[0]:.2f} z={j[1] and j[0]/j[1]/rd:.1f}'
                pr(f'   ZTF c{cc_} sep={sep:.1f} {fl} mag={x.mag.median():.1f} n={len(x)} in={ins.sum()}/{nn}nt A={A0:.2f}±{eA*rd:.2f} (x TESS; depth~{A0*tm.max()*100:.1f}%) z={A0/eA/rd:.1f} rd={rd:.2f} max other={np.nanmax(zz)/rd:.1f} frac>={np.mean(zz[fi]>=A0/eA):.4f}; ph.5 A={hf[0]:.2f}±{hf[1]*rd:.2f}{jk}; sin P,P/2,2P: {sn}')
                gs[(cc_,fl)]=(A0,eA*rd)
                if fl=='all' and cc_==0: pr('     pts '+' '.join(f'{a:+.2f}h n{k}{b}:{c_:.2f}±{d_:.2f}' for a,k,b,c_,d_ in sorted(zip(x.h[ins],x.n[ins],x['filter'][ins],x.flux[ins],x.err[ins]))[:45]))
        res['gr']=gs
        g=gr[gr.cl==0]
        for fl,x in g.groupby('filter'):
            x=x[np.abs(x.h)<max(6,3*h)]; ax[0,2].errorbar(x.h,x.flux,x.err,fmt='.',color=dict(g='g',r='r',i='k').get(fl,'b'),alpha=.6,label=fl)
        ax[0,2].set_ylim(.4,1.4); ax[0,2].axvspan(-h/2,h/2,alpha=.1); ax[0,2].legend()
    else: pr('   ground: empty')
    for a_,(n,d) in zip(ax[0],D.items()):
        x=ph(d.btjd.values,t0,P0)*P0*24; bw=h/5
        for lab,sel,col in(('all',d.sector>0,'k'),('S<56',d.sector<56,'b'),('S>=56',d.sector>=56,'r')):
            i=np.floor(x/bw)[sel]; X=[];Y=[];E=[]
            for j in range(-20,21):
                u=i==j
                if u.sum(): m,e=wm(d.flux.values[sel][u],d.w.values[sel][u]); X.append((j+.5)*bw);Y.append(m);E.append(e)
            a_.errorbar(X,Y,E,fmt='o-' if lab=='all' else '.',color=col,label=lab,alpha=1 if lab=='all' else .5,ms=4)
        a_.legend(); a_.set_title(f'{c} {n} P={P0} R*={R}'); a_.axvspan(-h/2,h/2,alpha=.1)
    xs=np.linspace(-4*h,4*h,300); ax[0,0].plot(xs,model(xs/24-best[3],P0,best[1],best[2],aR,10/1440),'g')
    g,o,red=Dz; ax[1,0].plot(g,o[:,0]/o[:,1]/red,lw=.6); ax[1,0].set_title('PSF box z vs phase')
    st=sum(np.nan_to_num(im[i]*iv[i]) for i in range(len(im)))/np.maximum(1e-9,sum(np.nan_to_num(iv[i]) for i in range(len(im))))
    ax[1,1].imshow(st,origin='lower'); ax[1,1].plot(sx,sy,'r+')
    for _,x in nb.iterrows():
        v=A[0]@np.array([x.east,x.north]); ax[1,1].plot(sx[0]+v[0],sy[0]+v[1],'wo',ms=max(1,20-x.tess_mag+2),mfc='none')
    ax[1,1].set_xlim(-.5,8.5);ax[1,1].set_ylim(-.5,8.5)
    ax[1,2].errorbar(ev[:,0],ev[:,2],ev[:,3],fmt='.') ; ax[1,2].set_title('aperture events')
    fig.tight_layout(); fig.savefig(f'{B}work/{c}.png',dpi=55); plt.close(fig)
    return '\n'.join(out),res
if __name__=='__main__':
    cs=sys.argv[1:] or [f'case_{i:02d}' for i in range(1,29)]
    with Pool(4) as p:
        with open(B+'work/out.txt','w') as F:
            for o,r in p.imap(run,cs): F.write(o+'\n'); F.flush()
