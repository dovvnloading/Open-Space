"""Everything needed to judge one signal by eye: python inspect_one.py TIC PERIOD T0 DURATION_H OUT.png   (env HZ)"""
import sys,numpy as np,pandas as pd,vet,srch,phot
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def folded(L,F,P,t0,key='f',win=1.0,w=.25):
  Q=vet.curves(L,F,1,key,win); t=np.concatenate([q[0] for q in Q]); x=np.concatenate([q[1] for q in Q]); e=np.concatenate([q[2] for q in Q]); d=((t-t0)/P+.5)%1-.5; return d*P*24,x,e
def main(i,P,t0,D,out,r=None):
  r=r if r is not None else pd.read_csv(vet.HERE+'/targets.csv.gz').set_index('ID').loc[i]; F=vet.flux(r.Tmag); L=vet.load(r); Q=vet.curves(L,F)
  E=vet.at(Q,P,t0,D); print('events'); S=sorted({(round(q[0][0]),n[0]) for q,n in zip(Q,[l for l in L])}); 
  for e in E: print('  E%5d BTJD %.3f depth %7.0f +- %5.0f ppm'%(e[0],t0+e[0]*P,e[1]*1e6,1e6/np.sqrt(e[2])))
  fig,a=plt.subplots(2,3,figsize=(17,9))
  for k,(key,c) in enumerate((('f','k'),('ap','C0'))):
    h,x,e=folded(L,F,P,t0,key); m=np.abs(h)<8; b=np.arange(-8,8.01,.25); j=np.digitize(h[m],b); w=1/e[m]**2; y=[np.sum((x[m]*w)[j==q])/max(w[j==q].sum(),1e-9)*1e3 for q in range(1,len(b))]; s=[1e3/np.sqrt(max(w[j==q].sum(),1e-9)) for q in range(1,len(b))]
    a[0,0].errorbar((b[1:]+b[:-1])/2+.05*k,y,s,fmt='o',c=c,ms=4,label=['PSF fit','3x3 aperture'][k])
  a[0,0].legend(); a[0,0].set_title(f'TIC {i} P={P:.5f} d'); a[0,0].set_xlabel('hours'); a[0,0].set_ylabel('ppt')
  h,x,e=folded(L,F,P,t0); ph=h/24/P; b=np.linspace(-.5,.5,int(min(P*24/max(D,.5),400))+1); j=np.digitize(ph,b); w=1/e**2; y=np.array([np.sum((x*w)[j==q])/max(w[j==q].sum(),1e-9) for q in range(1,len(b))])*1e3; a[0,1].plot((b[1:]+b[:-1])/2,y,'k.-',lw=.5); a[0,1].set_title('full phase')
  a[0,2].errorbar(E[:,0]*P+t0,E[:,1]*1e3,1e3/np.sqrt(E[:,2]),fmt='o'); a[0,2].axhline(0,c='k'); a[0,2].set_title('depth per event (ppt)')
  for q,c in zip((0,1),('C1','C2')):
    hh,xx,ee=folded(L,F,2*P,t0+q*P); m=np.abs(hh)<6; bb=np.arange(-6,6.01,.35); j=np.digitize(hh[m],bb); w=1/ee[m]**2; a[1,0].errorbar((bb[1:]+bb[:-1])/2,[np.sum((xx[m]*w)[j==z])/max(w[j==z].sum(),1e-9)*1e3 for z in range(1,len(bb))],[1e3/np.sqrt(max(w[j==z].sum(),1e-9)) for z in range(1,len(bb))],fmt='o',c=c,ms=4)
  a[1,0].set_title('odd / even')
  im=vet.image(L,P,t0,D,1,F); a[1,1].plot([0],[0],'r*',ms=14); a[1,1].plot([im['offE']],[im['offN']],'kx',ms=10); a[1,1].set_xlim(60,-60); a[1,1].set_ylim(-60,60); a[1,1].set_title('dimming position, arcsec'); print({k:round(v,2) for k,v in im.items()})
  try:
    import neighbours; N=neighbours.neighbours(r.ra,r.dec,70); a[1,1].scatter(N.dE,N.dN,s=np.clip(4*10**(-.2*(N.Tmag-16)),2,300),alpha=.5); print(N[['ID','Tmag','GAIAmag','plx','sep','dE','dN','disposition']].head(12).to_string())
  except Exception as ex: print('neighbours',ex)
  for k in range(len(Q)): a[1,2].plot(Q[k][0],Q[k][1]*1e3+0,',')
  for e in E: a[1,2].axvline(t0+e[0]*P,c='r',lw=.4)
  a[1,2].set_title('detrended, ppt'); plt.tight_layout(); plt.savefig(out,dpi=60); return L,Q,E
if __name__=='__main__': main(int(sys.argv[1]),*map(float,sys.argv[2:5]),sys.argv[5])
