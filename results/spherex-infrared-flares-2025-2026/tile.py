"""One nside=4 (nested) HEALPix tile of the SPHEREx D5 three-pass variability search.
usage: tile.py TILE INDEX.csv OUTDIR [nproc]"""
import sys,csv,re,time,json,numpy as np,multiprocessing as mp,os,io
import pandas as pd
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from astropy_healpix import HEALPix
from astropy import units as u
from astropy.wcs import WCS
from spxlib import *
import rget, pyarrow.parquet as pq
H4=HEALPix(nside=4,order='nested'); H32=HEALPix(nside=32,order='nested')
SEED=20261231; MINN=4; GAP=40.  # injections; detections per pass; days between passes
hp=lambda H,ra,dec: H.lonlat_to_healpix(np.asarray(ra)*u.deg,np.asarray(dec)*u.deg)
def proj(ra,dec,r0,d0):
    r,d,d0=np.radians(np.asarray(ra)-r0),np.radians(dec),np.radians(d0); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(r)
    k=206264.806; return k*np.cos(d)*np.sin(r)/c,k*(np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(r))/c
def exposures(tile,idx):
    I=pd.read_csv(idx); g=np.array([-1019.5,-510,0,510,1019.5]); X,Y=[a.ravel() for a in np.meshgrid(g,g)]
    xi=I.pc11.values[:,None]*X+I.pc12.values[:,None]*Y; et=I.pc21.values[:,None]*X+I.pc22.values[:,None]*Y
    d0=np.radians(I.dec.values)[:,None]; xi,et=np.radians(xi),np.radians(et); D=np.cos(d0)-et*np.sin(d0)
    ra=I.ra.values[:,None]+np.degrees(np.arctan2(xi,D)); dec=np.degrees(np.arctan2(np.sin(d0)+et*np.cos(d0),np.hypot(xi,D)))
    return I[(hp(H4,ra%360,dec)==tile).any(1)].sort_values('mjd').reset_index(drop=True)
def allwise(tile):
    cols=['ra','dec','w1mpro','w2mpro','w3mpro','w4mpro','w2snr','ext_flg','cc_flags','j_m_2mass','k_m_2mass','source_id']
    p0='wise/allwise/catalogs/p3as_psd/healpix_k5/wise-allwise.parquet/healpix_k0=%d/healpix_k5=%d/part0.snappy.parquet'
    rget.B='https://nasa-irsa-wise.s3.amazonaws.com/'
    import concurrent.futures as cf
    def one(q):
        k=p0%(q//1024,q); s=rget.S(); n=int(s.head(rget.B+k,timeout=60).headers['Content-Length'])
        return rget.read(k,n,cols,gap=30000)[0].to_pandas()
    with cf.ThreadPoolExecutor(16) as ex: A=pd.concat(list(ex.map(one,range(tile*64,tile*64+64))),ignore_index=True)
    A['fw1']=309.54e6*10**(-.4*A.w1mpro); A['fw2']=171.787e6*10**(-.4*A.w2mpro)   # uJy
    l=np.log(4.1/3.3526)/np.log(4.6028/3.3526); A['f41']=A.fw1**(1-l)*A.fw2**l
    return A
_G={}
def work(a):
    i,path,inj=a
    try:
        im,h=load(path); w=WCS(h)
        if inj is not None and len(inj):
            x,y=w.all_world2pix(inj[:,0],inj[:,1],0,quiet=True); ok=(x>3)&(y>3)&(x<2036)&(y<2036); im=im.copy()
            for xx,yy,ff in zip(x[ok],y[ok],inj[ok,2]):
                jx,jy=int(round(xx)),int(round(yy)); im[jy-2:jy+3,jx-2:jx+3]+=ff*prof(OFF+jy-yy)[:,None]*prof(OFF+jx-xx)[None,:]
        b,s=background(im); res=im-b; r0=np.where(np.isfinite(res),res,0)
        g=nd.gaussian_filter(r0,.8); mx=nd.maximum_filter(g,3); yy,xx=np.where((g==mx)&(g>5*.36*s)); m=(yy>3)&(xx>3)&(yy<2036)&(xx<2036); yy,xx=yy[m],xx[m]
        p=lambda a,b_,c: .5*(a-c)/np.where(abs(a-2*b_+c)>0,a-2*b_+c,1)
        dx=np.clip(p(g[yy,xx-1],g[yy,xx],g[yy,xx+1]),-.6,.6); dy=np.clip(p(g[yy-1,xx],g[yy,xx],g[yy+1,xx]),-.6,.6)
        f,e,c=psfphot(res,s,xx+dx,yy+dy); ra,dec=w.all_pix2world(xx+dx,yy+dy,0)
        k=np.isfinite(f)&(f>0); k&=hp(H4,ra%360,dec)==_G['tile']
        return i,np.c_[ra[k]%360,dec[k]],np.c_[f[k],e[k],c[k],xx[k]+dx[k],yy[k]+dy[k]].astype('f4'),float(h['MJD-AVG']),h.tostring(),float(np.nanmedian(e)),''
    except Exception as ex: return i,None,None,0,'',0,repr(ex)[:120]
def main(tile,idx,out,nproc=6):
    t0=time.time(); _G['tile']=tile; os.makedirs(out,exist_ok=True); E=exposures(tile,idx); A=allwise(tile)
    c=H4.healpix_to_lonlat(tile); r0,d0=c[0].deg.item(),c[1].deg.item(); rng=np.random.default_rng(SEED+tile)
    # injections: only in exposures of the newest pass (mjd > 61180): half on blank sky, half on AllWISE hosts
    hosts=A[(A.f41>300)&(A.f41<8000)].sample(600,random_state=SEED+tile); n=600
    z=rng.uniform(-1,1,80000); rr=rng.uniform(0,360,80000); dd=np.degrees(np.arcsin(z)); q=hp(H4,rr,dd)==tile; rr,dd=rr[q][:n],dd[q][:n]
    if len(rr)<n: rr=np.r_[rr,rr]; dd=np.r_[dd,dd+.01]; rr,dd=rr[:n],dd[:n]
    fl=lambda m: 10**rng.uniform(np.log10(400),np.log10(8000),m)
    inj=np.vstack([np.c_[rr,dd,fl(len(rr)),np.zeros(len(rr))],np.c_[hosts.ra,hosts.dec,fl(600),hosts.f41]])
    NEW=61180.
    jobs=[(i,p,inj if m>NEW else None) for i,(p,m) in enumerate(zip(E.path,E.mjd))]
    with mp.Pool(nproc) as pool: O=list(pool.imap_unordered(work,jobs,chunksize=4))
    bad=[(o[0],o[6]) for o in O if o[1] is None]; O=sorted([o for o in O if o[1] is not None],key=lambda o:o[0]); t1=time.time()
    P=np.vstack([o[1] for o in O]); F=np.vstack([o[2] for o in O]); ex=np.concatenate([np.full(len(o[1]),j,'i4') for j,o in enumerate(O)]); mj=np.array([o[3] for o in O])
    x,y=proj(P[:,0],P[:,1],r0,d0); g=3.; ix,iy=np.round((x-x.min())/g).astype(int)+2,np.round((y-y.min())/g).astype(int)+2
    M=np.zeros((iy.max()+3,ix.max()+3),'u2'); np.add.at(M,(iy,ix),1); m3=nd.uniform_filter(M.astype('f4'),3)*9; mxx=nd.maximum_filter(m3,3)
    py,px=np.where((m3==mxx)&(m3>=MINN-.1)); ox,oy=(px-2)*g+x.min(),(py-2)*g+y.min(); del M,m3,mxx
    for _ in range(2):
        d,j=cKDTree(np.c_[ox,oy]).query(np.c_[x,y],distance_upper_bound=4.5); k=np.isfinite(d); n=np.bincount(j[k],minlength=len(ox)); keep=n>=1
        ox=np.bincount(j[k],x[k],len(ox))[keep]/n[keep]; oy=np.bincount(j[k],y[k],len(oy))[keep]/n[keep]
        # merge duplicates closer than 4 arcsec
        pr=cKDTree(np.c_[ox,oy]).query_pairs(4.,output_type='ndarray'); kill=np.zeros(len(ox),bool)
        if len(pr): kill[np.where(n[keep][pr[:,0]]>=n[keep][pr[:,1]],pr[:,1],pr[:,0])]=True
        ox,oy=ox[~kill],oy[~kill]
    d,j=cKDTree(np.c_[ox,oy]).query(np.c_[x,y],distance_upper_bound=4.); k=np.isfinite(d)
    D=pd.DataFrame(dict(o=j[k],ex=ex[k],t=mj[ex[k]],f=F[k,0],e=F[k,1],c=F[k,2],ra=P[k,0],dec=P[k,1],d=d[k])).sort_values(['o','ex','d']).drop_duplicates(['o','ex']).sort_values(['o','t'])
    new=(D.o.diff()!=0)|(D.t.diff()>GAP); D['v']=new.cumsum(); G=D.groupby('v')
    V=G.agg(o=('o','first'),n=('f','size'),f=('f','median'),sd=('f','std'),e=('e','median'),c=('c','median'),t0=('t','min'),t1=('t','max'),ra=('ra','median'),dec=('dec','median'))
    V['err']=np.sqrt((1.2533*V.sd.fillna(V.e)/np.sqrt(V.n))**2+(V.e/np.sqrt(V.n))**2); V=V.reset_index(drop=True)
    V.attrs={}
    # coverage for (object, pass window) lacking a detection group
    wcs=[WCS(fits.Header.fromstring(o[4])) for o in O]
    # tile-level pass windows
    ts=np.sort(mj); br=np.where(np.diff(ts)>GAP)[0]; win=[(a[0],a[-1]) for a in np.split(ts,br+1)]
    good=V[V.n>=MINN]; ob=good.groupby('o').f.agg(['max','min','size']); 
    J=cKDTree(np.c_[proj(A.ra,A.dec,r0,d0)])
    summ=dict(tile=tile,ra0=r0,dec0=d0,exposures=len(E),read=len(O),failed=bad,detections=len(P),objects=int(good.o.nunique()),windows=win,seconds_io=round(t1-t0),med_err=float(np.median([o[5] for o in O])))
    # A: pairs of detected passes. fast vector: per object, hi and lo pass
    hi=good.loc[good.groupby('o').f.idxmax()].set_index('o'); lo=good.loc[good.groupby('o').f.idxmin()].set_index('o'); two=hi.index[(hi.t0!=lo.t0)]
    T=hi.loc[two].join(lo.loc[two],lsuffix='_hi',rsuffix='_lo'); T['ratio']=T.f_hi/T.f_lo; T['sig']=(T.f_hi-T.f_lo)/np.sqrt(T.err_hi**2+T.err_lo**2+(.03*T.f_hi)**2); T['kind']='A'
    bins=[300,500,1000,2000,5000,2e4,1e5,1e7]; summ['pairs']=int(len(T)); summ['ratio_quant']={str(a):[int(s.sum())]+[round(float(v),3) for v in np.quantile(T.ratio[s],[.5,.9,.99,.999])] for a,b in zip(bins,bins[1:]) for s in [(T.f_lo>=a)&(T.f_lo<b)] if s.sum()>50}
    CA=T[(T.ratio>=1.25)&(T.f_hi-T.f_lo>=400)&(T.sig>=5)].reset_index()
    # L: strong pass, other covered pass with (almost) no detections
    st=good[(good.f>=900)&(good.f/good.err>=6)]; rows=[]; nv=V.groupby(['o'])
    allv={o:g for o,g in V[V.o.isin(st.o)].groupby('o')}
    one=[(o,g) for o,g in allv.items() if len(g[g.n>=MINN])<len(win) and g[g.n>=MINN].f.max()>=900]
    if one:
        rr=np.array([[g.ra.iloc[g.n.values.argmax()],g.dec.iloc[g.n.values.argmax()]] for o,g in one]); cov=np.zeros((len(one),len(O)),bool)
        for jx,w in enumerate(wcs):
            sep=np.hypot((rr[:,0]-w.wcs.crval[0]+180)%360-180,0)*np.cos(np.radians(w.wcs.crval[1])); s=np.where((abs(sep)<4)&(abs(rr[:,1]-w.wcs.crval[1])<4))[0]
            if len(s):
                xx,yy=w.wcs_world2pix(rr[s,0],rr[s,1],0); cov[s,jx]=(xx>12)&(yy>12)&(xx<2027)&(yy<2027)
        for (o,g),cv in zip(one,cov):
            gh=g[g.n>=MINN]; b=gh.loc[gh.f.idxmax()]
            for a,z in win:
                cc=(mj>=a)&(mj<=z)&cv; nc=int(cc.sum()); gg=g[(g.t0>=a)&(g.t1<=z)]; nd_=int(gg.n.sum())
                if nc>=6 and nd_<=.25*nc and not (b.t0>=a and b.t1<=z): rows.append(dict(o=o,f_hi=b.f,err_hi=b.err,n_hi=b.n,t0_hi=b.t0,t1_hi=b.t1,ra_hi=b.ra,dec_hi=b.dec,c_hi=b.c,f_lo=np.nan,n_lo=nd_,cov_lo=nc,t0_lo=mj[cc].min(),t1_lo=mj[cc].max(),kind='L'))
    CL=pd.DataFrame(rows)
    # W: newest passes far above the 2010 AllWISE level
    d,jw=J.query(np.c_[ox[hi.index],oy[hi.index]]); Wm=hi.assign(dw=d,fw=A.f41.values[jw],ext=A.ext_flg.values[jw]); s=(Wm.dw<3)&(Wm.fw>300)
    sc=float(np.median((Wm.f/Wm.fw)[s&(Wm.fw>1000)&(Wm.fw<20000)])); summ['spx_over_wise']=sc; W=Wm[s&(Wm.f/Wm.fw/sc>=1.6)&(Wm.f-Wm.fw*sc>=800)].reset_index().rename(columns=dict(f='f_hi',err='err_hi',n='n_hi',t0='t0_hi',t1='t1_hi',ra='ra_hi',dec='dec_hi',c='c_hi')); W['f_lo']=W.fw*sc; W['kind']='W'
    C=pd.concat([CA,CL,W],ignore_index=True,sort=False)
    # number of exposures covering each candidate during its high pass
    cv=np.zeros(len(C),int); rh,dh,ta,tb=C.ra_hi.values,C.dec_hi.values,C.t0_hi.values,C.t1_hi.values
    for jx,w in enumerate(wcs):
        s=np.where((abs((rh-w.wcs.crval[0]+180)%360-180)*np.cos(np.radians(w.wcs.crval[1]))<4)&(abs(dh-w.wcs.crval[1])<4)&(mj[jx]>=ta-1e-4)&(mj[jx]<=tb+1e-4))[0]
        if len(s): xx,yy=w.wcs_world2pix(rh[s],dh[s],0); cv[s]+=(xx>12)&(yy>12)&(xx<2027)&(yy<2027)
    C['cov_hi']=cv; C=C[(C.kind!='L')|(C.n_hi>=.5*C.cov_hi)&(C.n_hi>=6)].reset_index(drop=True)
    cx,cy=ox[C.o],oy[C.o]; d,jw=J.query(np.c_[cx,cy]); 
    for q in ('fw1','fw2','f41','w3mpro','w4mpro','w2snr','ext_flg','cc_flags','j_m_2mass','k_m_2mass','source_id'): C['aw_'+q]=A[q].values[jw]
    C['aw_d']=d; nb=J.query_ball_point(np.c_[cx,cy],180.); nbf=[]
    ax,ay=proj(A.ra,A.dec,r0,d0); fw2=A.fw2.fillna(0).values
    for q,(a,b) in enumerate(zip(cx,cy)):
        l=np.array(nb[q],int); r=np.hypot(ax[l]-a,ay[l]-b); g=fw2[l]; o=r>3; nbf.append([g[o&(r<15)].max(initial=0),g[o&(r<30)].max(initial=0),g[o&(r<60)].max(initial=0),g.max(initial=0)])
    C[['nb15','nb30','nb60','nb180']]=np.array(nbf).reshape(-1,4); C['tile']=tile
    di,ji=cKDTree(np.c_[proj(inj[:,0],inj[:,1],r0,d0)]).query(np.c_[cx,cy]); C['inj']=np.where(di<6,ji,-1)
    # injection truth: covered at least MINN times in newest and in an earlier pass
    ci=np.zeros((len(inj),2),int)
    for jx,w in enumerate(wcs):
        s=np.where((abs((inj[:,0]-w.wcs.crval[0]+180)%360-180)*np.cos(np.radians(w.wcs.crval[1]))<4)&(abs(inj[:,1]-w.wcs.crval[1])<4))[0]
        if len(s): xx,yy=w.wcs_world2pix(inj[s,0],inj[s,1],0); ci[s,int(mj[jx]>NEW)]+=(xx>12)&(yy>12)&(xx<2027)&(yy<2027)
    I=pd.DataFrame(inj,columns=['ra','dec','flux','host']); I['cov_old'],I['cov_new']=ci[:,0],ci[:,1]; I['tile']=tile
    C.to_csv(f'{out}/cand_{tile}.csv',index=False,float_format='%.6g'); I.to_csv(f'{out}/inj_{tile}.csv',index=False,float_format='%.6g')
    # light curves of candidates
    L=D[D.o.isin(C.o)&~D.o.isin(C.o[C.inj>=0])]; L[['o','t','f','e','c','ra','dec']].assign(tile=tile).to_csv(f'{out}/lc_{tile}.csv.gz',index=False,float_format='%.7g')
    summ['candidates']={k:int(v) for k,v in C[C.inj<0].kind.value_counts().items()}; summ['seconds']=round(time.time()-t0); json.dump(summ,open(f'{out}/sum_{tile}.json','w'),indent=1,default=float); print(json.dumps(summ,default=float))
if __name__=='__main__': main(int(sys.argv[1]),sys.argv[2],sys.argv[3],int(sys.argv[4]) if len(sys.argv)>4 else 6)
