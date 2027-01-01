"""NASA 2-min light curves (SAP and PDCSAP) through my own detrending and box/phase scan"""
from r3 import *
from concurrent.futures import ThreadPoolExecutor
import spoc_check as SC
def job(k):
  r=c.loc[k]; res=json.load(open(f'res_{k}.json')); P,t0=res['P'],res['t0']; tm=res['t14max']; D=r.duration_h; out=[k]
  L=sorted([SC.read(x) for x in SC.keys(int(r.TIC))],key=lambda l:l[3])
  out.append(('sectors',[l[3] for l in L],'crowd',[round(float(l[2]),2) for l in L]))
  for col in('PDCSAP_FLUX','SAP_FLUX'):
    Q=[]
    for d,q,cr,s in L:
      g=q&np.isfinite(d[col])&np.isfinite(d['TIME']); t=d['TIME'][g]; f=d[col][g]
      if len(t)<1000: continue
      z=np.zeros(len(t)); w=dict(t=t,bk=np.nan_to_num(d['SAP_BKG'][g]),chi=1+1e-6*np.sin(np.arange(len(t))),jx=1e-6*np.sin(np.arange(len(t))),jy=1e-6*np.cos(np.arange(len(t))))
      cl=clean(w,f-np.median(f),np.median(f)*(cr if col=='SAP_FLUX' else 1))
      if cl is None: continue
      a,b,e=cl; b,i=harm(a,b,e); Q.append((f's{s:04d}',a,b,e,i))
    if not Q: continue
    Z=ser(Q,D); E=events(Z,P,t0); x=comb_(E); ph,M=scan(Z,P,t0,D); far=np.minimum(ph,P-ph)>3.5*D/24; tf=trapfit(Q,P,t0,tm)
    secs=[(int(u),round(comb_(E[E[:,3]==u])[2],1)) for u in np.unique(E[:,3])]; oe=[comb_(E[E[:,0]%2==j]) for j in(0,1)]
    out.append((col,'n',len(E),'depth',round(x[0]*1e3,2),'+-',round(x[1]*1e3,2),'sig',round(x[2],1),'other max',round(M[far].max(),1),'at',round(ph[far][M[far].argmax()]/P,3),'min',round(M[far].min(),1),'half',round(comb_(events(Z,P,t0+P/2))[2],1),'odd/even',[round(v[0]*1e3,1) for v in oe],'sec',secs,'T14',float(tf['T14']),[float(v) for v in tf['r2']],'flat',float(tf['flat']),'tl',float(tf['too_long_dchi2'])))
  return out
if __name__=='__main__':
  ks=sys.argv[1].split(',')
  with ThreadPoolExecutor(1) as _: pass
  with ProcessPoolExecutor(3) as ex:
    for x in ex.map(job,ks): print(*x,'\n',sep='\n  ',flush=True)
