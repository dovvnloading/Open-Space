"""ZTF neighbour check for C04: phase scan of the star at 5 arcsec, and period check"""
import pandas as pd,numpy as np
d=pd.read_pickle('z/ztf_385652257.pkl')
for lo,hi in((-1,1),(2.5,3.5),(4.8,5.5)):
  B=[];Y=[];S=[]
  for _,r in d[(d.sep>lo)&(d.sep<hi)].iterrows():
    lc=r.lightcurve; lc=pd.DataFrame({k:np.asarray(lc[k]) for k in lc}) if isinstance(lc,dict) else pd.DataFrame(lc); lc=lc[(lc.catflags==0)&(lc.magerr<.1)]
    if len(lc)<15: continue
    f=10**(-.4*(lc.mag.values-np.median(lc.mag))); s=1.4826*np.median(abs(f-1)); B.append(lc.hmjd.values+2400000.5-2457000+.0008);Y.append(f-1);S.append(np.full(len(f),s))
  b,y,s=map(np.concatenate,(B,Y,S)); P,t0=9.879277,3701.32504
  def q(P,t0,D=2.0): h=(b-t0)/P; h=(h-np.round(h))*P*24; i=abs(h)<D/2; return (-np.sum(y[i]/s[i]**2)/np.sum(1/s[i]**2)*1e3,np.sum(1/s[i]**2)**-.5*1e3,i.sum(),h,i) if i.sum() else (0,1,0,h,i)
  a=q(P,t0); ph=np.arange(0,1,.004); z=np.array([(lambda v:v[0]/v[1])(q(P,t0+x*P)) for x in ph]); n=np.array([q(P,t0+x*P)[2] for x in ph]); far=(ph>.01)&(ph<.99)
  print('sep',lo,hi,'N',len(b),'scatter ppt',round(np.median(s)*1e3),'in-transit',np.round(a[:3],1),'sig',round(a[0]/a[1],1),'| other phases max',z[far].max().round(1),'at',ph[far][z[far].argmax()].round(3),'min',z[far].min().round(1))
  w=abs(a[3])<4; o=np.argsort(a[3][w]); print('  hours,ppt,epoch',[(round(x,1),int(v*1e3),int(e)) for x,v,e in zip(a[3][w][o],y[w][o],np.round((b[w][o]-t0)/P))])
  dp=np.sort(-y/s)[::-1][:12]; j=np.argsort(y/s)[:12]; print('  deepest points: phase,ppt',[(round(((b[x]-t0)/P)%1,3),int(y[x]*1e3)) for x in j])
