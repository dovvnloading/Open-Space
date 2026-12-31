"""Ten-year NEOWISE history and Gaia DR3 match of every confirmed source (rules 7 and 8).
usage: wise_history.py CONFIRMED.csv OUT.csv   (columns tile,o,ra_hi,dec_hi; gaia_partitions.csv lists the HATS partitions)"""
import sys,os,json,types,multiprocessing as mp
import numpy as np,pandas as pd,requests,concurrent.futures as cf,pyarrow.parquet as pq,rget,threading
from astropy_healpix import HEALPix
import astropy.units as u
H=HEALPix(nside=32,order='nested'); W='https://nasa-irsa-wise.s3.amazonaws.com/'; 
COL=['ra','dec','mjd','w1mpro','w1sigmpro','w2mpro','w2sigmpro','cc_flags','qual_frame','qi_fact','saa_sep','moon_masked','nb']
_f={}; _k=threading.Lock()
def meta(k):
    if k not in _f:
        n=int(rget.S().head(W+k,timeout=60).headers['Content-Length']); a=max(0,n-3_000_000); d=rget.rng(k,a,n)
        import struct; m=struct.unpack('<I',d[-8:-4])[0]+8
        if m>len(d): a=n-m; d=rget.rng(k,a,n)
        f=rget.F(n); f.add(a,d); _f[k]=(n,a,d,pq.ParquetFile(f).metadata)
    return _f[k]
def near(k,ra,dec,cols,rad=3.):
    rget.B=W; n,a,d,m=meta(k); names={m.schema.column(i).path:i for i in range(m.num_columns)}; ir,id_=names['ra'],names['dec']; dd=rad/3600; dr=dd/np.cos(np.radians(dec)); out=[]
    for g in range(m.num_row_groups):
        rg=m.row_group(g); sr,sd=rg.column(ir).statistics,rg.column(id_).statistics
        if sr is not None and (sr.max<ra-dr or sr.min>ra+dr or sd.max<dec-dd or sd.min>dec+dd): continue
        f=rget.F(n); f.add(a,d); R=[]
        for c in cols:
            if c not in names: continue
            q=rg.column(names[c]); o=q.data_page_offset; o=min(o,q.dictionary_page_offset) if q.dictionary_page_offset else o; R.append((o,o+q.total_compressed_size))
        R.sort(); M=[]
        for x,y in R:
            if M and x-M[-1][1]<200000: M[-1][1]=max(y,M[-1][1])
            else: M.append([x,y])
        for x,y in M: f.add(x,rget.rng(k,x,y))
        f.seek(0); t=pq.ParquetFile(f).read_row_group(g,columns=[c for c in cols if c in names],use_threads=False).to_pandas()
        s=np.hypot((t.ra-ra)*np.cos(np.radians(dec)),t.dec-dec)*3600<rad; out.append(t[s])
    return pd.concat(out) if out else pd.DataFrame(columns=cols)
def neowise(ra,dec,rad=3.):
    q=int(H.lonlat_to_healpix(ra*u.deg,dec*u.deg)); ks=[f'wise/neowiser/catalogs/p1bs_psd/healpix_k5/year{y}/neowiser-healpix_k5-year{y}.parquet/healpix_k0={q//1024}/healpix_k5={q}/part0.snappy.parquet' for y in range(1,12)]
    with cf.ThreadPoolExecutor(4) as ex: return pd.concat(list(ex.map(lambda k:near(k,ra,dec,COL,rad),ks))).sort_values('mjd')
def visits(t):
    t=t[(t.qual_frame>0)&(t.qi_fact>0)&(t.w2mpro.notna())]; 
    if not len(t): return pd.DataFrame()
    v=(t.mjd.diff()>30).cumsum(); g=t.groupby(v); r=g.agg(mjd=('mjd','mean'),n=('w2mpro','size'),w1=('w1mpro','median'),w2=('w2mpro','median'),s1=('w1mpro','std'),s2=('w2mpro','std')); r['e2']=1.2533*r.s2/np.sqrt(r.n); r['e1']=1.2533*r.s1/np.sqrt(r.n); return r[r.n>=4].reset_index(drop=True)
P=set(map(tuple,pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gaia_partitions.csv')).values.tolist()))
GC=['source_id','ra','dec','parallax','parallax_error','pm','pmra','pmra_error','pmdec','pmdec_error','phot_g_mean_mag','bp_rp','phot_variable_flag','ruwe','in_qso_candidates','in_galaxy_candidates','classprob_dsc_combmod_star']
def gaia(ra,dec,rad=3.):
    for o in range(2,8):
        q=int(HEALPix(nside=2**o,order='nested').lonlat_to_healpix(ra*u.deg,dec*u.deg))
        if (o,q) in P:
            import rget; k=f'gaia/gaia_dr3/public/hats/gaia/dataset/Norder={o}/Dir={q//10000*10000}/Npix={q}.parquet'
            return near2(k,ra,dec,rad)
def near2(k,ra,dec,rad):
    # as neo.near but on the Gaia bucket
    import rget,pyarrow.parquet as pq; base='https://stpubdata.s3.amazonaws.com/'; n=int(rget.S().head(base+k,timeout=60).headers['Content-Length']); old=rget.B; rget.B=base; f=rget.footer(k,n,3000000); m=pq.ParquetFile(f).metadata; nm={m.schema.column(i).path:i for i in range(m.num_columns)}; out=[]
    dd=rad/3600; dr=dd/np.cos(np.radians(dec))
    for g in range(m.num_row_groups):
        r=m.row_group(g); a,b=r.column(nm['ra']).statistics,r.column(nm['dec']).statistics
        if a.max<ra-dr or a.min>ra+dr or b.max<dec-dd or b.min>dec+dd: continue
        for c in GC:
            if c in nm:
                q=r.column(nm[c]); o=q.data_page_offset; o=min(o,q.dictionary_page_offset) if q.dictionary_page_offset else o; f.add(o,rget.rng(k,o,o+q.total_compressed_size))
        f.seek(0); t=pq.ParquetFile(f,pre_buffer=False).read_row_group(g,columns=[c for c in GC if c in nm],use_threads=False).to_pandas(); s=np.hypot((t.ra-ra)*np.cos(np.radians(dec)),t.dec-dec)*3600<rad; out.append(t[s].assign(sep=np.hypot((t.ra-ra)*np.cos(np.radians(dec)),t.dec-dec)[s]*3600))
    rget.B=old; return pd.concat(out).sort_values('sep') if out else pd.DataFrame()
def job(r):
    o=dict(tile=r.tile,o=r.o)
    try:
        _f.clear(); v=visits(neowise(r.ra_hi,r.dec_hi,3.)); o['nv']=len(v)
        if len(v):
            m=v.w2.median(); d=v.w2-m; o.update(w2med=m,w1med=v.w1.median(),w2rob=1.4826*np.median(abs(d)),w2max=float(abs(d).max()),w2maxsig=float((abs(d)/np.hypot(v.e2.fillna(.1),.02)).max()),w2chi=float(((d/np.hypot(v.e2.fillna(.1),.02))**2).sum()/max(len(v)-1,1)),lc=json.dumps([[round(a,1),round(b,3),round(c,3),round(e,3) if e==e else None] for a,b,c,e in zip(v.mjd,v.w1,v.w2,v.e2)]))
        g=gaia(r.ra_hi,r.dec_hi)
        if g is not None and len(g):
            q=g.iloc[0]; o.update({'g_'+c:q[c] for c in GC if c in g.columns}); o['g_sep']=q.sep
            o['star']=bool((q.parallax/q.parallax_error>5) or (np.hypot(q.pmra/q.pmra_error,q.pmdec/q.pmdec_error)>5)) if q.parallax==q.parallax else False
    except Exception as e: o['err']=repr(e)[:150]
    return o
if __name__=='__main__':
    F=pd.read_csv(sys.argv[1]); R=[types.SimpleNamespace(**d) for d in F[['tile','o','ra_hi','dec_hi']].to_dict('records')]
    with mp.Pool(3,maxtasksperchild=4) as p: O=list(p.imap_unordered(job,R))
    pd.DataFrame(O).merge(F,on=['tile','o'],suffixes=('','_x')).to_csv(sys.argv[2],index=False)
