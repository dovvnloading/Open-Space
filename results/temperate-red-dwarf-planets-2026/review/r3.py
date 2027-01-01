from r2 import *
def trap(t,T14,f,exp):
  o=0; K=5 if exp>.005 else 1
  for s in (np.arange(K)+.5)/K-.5:
    a=np.abs(t+s*exp); T23=T14*f; o=o+np.clip((T14/2-a)/max((T14-T23)/2,1e-4),0,1)
  return o/K
def trapfit(Q,P,t0,tm):
  W=max(3*tm/24,.2); EV=[]
  for n,t,x,e,_ in Q:
    m=np.round((t-t0)/P); dt=t-t0-m*P; exp=max(np.median(np.diff(t)),ST)
    for q in np.unique(m):
      i=(m==q)&(np.abs(dt)<W)
      if (i&(dt<-.6*tm/24)).sum()<4 or (i&(dt>.6*tm/24)).sum()<4 or (i&(np.abs(dt)<tm/48)).sum()<1: continue
      B=np.c_[np.ones(i.sum()),dt[i],dt[i]**2]/e[i,None]; B=np.linalg.qr(B)[0]; y=x[i]/e[i]; y=y-B@(B.T@y); s=max(1,y.std()); EV.append((dt[i],y/s,1/e[i]/s,B,exp))
  Ts=np.arange(.3,2.6*tm,.1*tm); fs=np.array([0,.3,.6,.9]); C=np.zeros((len(Ts),len(fs),7)); dpt=C.copy(); os_=np.linspace(-.35,.35,7)*tm/24
  for i,T in enumerate(Ts):
    for j,f in enumerate(fs):
      for k,o in enumerate(os_):
        N=V=0
        for dt,y,w,B,ex in EV:
          m=-trap(dt-o,T/24,f,ex)*w; m=m-B@(B.T@m); N+=m@y;V+=m@m
        C[i,j,k]=N*abs(N)/V; dpt[i,j,k]=N/V
  b=np.unravel_index(C.argmax(),C.shape); pT=C.max((1,2)); ok=Ts[pT>pT.max()-1]; ok2=Ts[pT>pT.max()-4]; pf=C.max((0,2)); lim=C[Ts<=1.1*tm].max()
  return dict(T14=round(Ts[b[0]],2),r1=(round(ok.min(),2),round(ok.max(),2)),r2=(round(ok2.min(),2),round(ok2.max(),2)),flat=fs[b[1]],flat_dchi2=dict(zip(fs.tolist(),np.round(pf.max()-pf,1).tolist())),depth=round(dpt[b]*1e3,2),sig=round(C.max()**.5,1),too_long_dchi2=round(C.max()-lim,1))
def bias(L,c,nb):
  """where the PRF model puts the star itself in the median images (neighbours fixed at catalogue fluxes)"""
  yy,xx=np.mgrid[0:9,0:9]; B=np.c_[np.ones(81),(xx-4).ravel()/9,(yy-4).ravel()/9]; F=15000*10**(-.4*(c.Tmag-10)); R=[]; rr=None
  nn=nb[(nb.sep22<110)&nb.Tmag.notna()]
  for n,x,y,q in L:
    w=q['wcs']; M=np.linalg.inv(np.array([[w['CD1_1'],w['CD1_2']],[w['CD2_1'],w['CD2_2']]])*3600); im=q['med'].ravel().astype(float).copy(); r=np.hypot(xx-x,yy-y).ravel()
    for a,b,T in zip(nn.dE22,nn.dN22,nn.Tmag): dx,dy=M@np.array([a,b]); im-=15000*10**(-.4*(T-10))*phot.prf(xx-x-dx,yy-y-dy).ravel()
    k=r<2.6; best=None
    for de in np.arange(-8,8.1,1):
      for ra in np.arange(-8,8.1,1):
        dx,dy=M@np.array([ra,de]); A=np.c_[phot.prf(xx-x-dx,yy-y-dy).ravel(),B][k]; co,*_=np.linalg.lstsq(A,im[k],rcond=None); s=((im[k]-A@co)**2).sum()
        if best is None or s<best[0]: best=(s,ra,de,co[0]/F)
    R.append(best[1:])
  R=np.array(R); return [round(v,2) for v in np.median(R,0)],[round(v,2) for v in R.std(0)]
def job(k):
  r,L,F=ld(k); res=json.load(open(f'res_{k}.json')); P,t0=res['P'],res['t0']; Q=prepare(L,F); tm=res['t14max']; nb=pd.read_csv(f'nb_{int(r.TIC)}.csv')
  o=trapfit(Q,P,t0,tm); b=bias(L,r,nb); D=min(r.duration_h,1.3*tm) if k not in('C02','C12') else r.duration_h
  I=diffimg(L,P,t0,D,F); nn=nb[(nb.sep22<40)&nb.Tmag.notna()]; 
  # target vs each neighbour, positions both shifted by the measured median-image bias
  s0=sky(I,[(0,0),(b[0][0],b[0][1])],D)[1]; am,sg=sky(I,list(zip(nn.dE22+b[0][0],nn.dN22+b[0][1])),D) if len(nn) else ([],[])
  g=[(x,y) for x in np.arange(-20,20.1,1.) for y in np.arange(-20,20.1,1.)]; s=sky(I,g,D)[1]; w=np.exp(.5*(np.clip(s,0,None)**2-s.max()**2)); w/=w.sum(); m=w@np.array(g); e=np.sqrt(w@(np.array(g)-m)**2)
  N=[(int(a.ID),round(a.sep22,1),(round(a.dE22,1),round(a.dN22,1)),round(a.Tmag,1),round(float(np.sign(v)*v*v-s0[1]**2),1),round(float(f/(15000*10**(-.4*(a.Tmag-10)))),3)) for a,v,f in zip(nn.itertuples(),sg,am)]
  N=[x for x in N if x[5]<1.0 and x[4]>-16]
  return k,o,tm,'bias(E,N,fluxratio)',b,'cen',m.round(1).tolist(),e.round(1).tolist(),'corrected offset sigma',round(float(np.hypot(*((m-np.array(b[0][:2]))/e))),1),'nev_img',sum(i[-1] for i in I),'neighbours still allowed (dchi2 vs target, needed eclipse)',sorted(N,key=lambda x:-x[4])[:10]
if __name__=='__main__':
  ks=sys.argv[1].split(',')
  with ProcessPoolExecutor(3) as ex:
    for x in ex.map(job,ks): print(*x,'\n',sep=' | ',flush=True)
