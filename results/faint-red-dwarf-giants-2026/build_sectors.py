"""Which TESS sector, camera and detector saw each star, from the image WCS.  Needs g.parquet (build_catalog.py output with cuts) and HZ/tails (tails.py)."""
# which TGLC sector/camera/ccd files should exist for each star
import numpy as np,pandas as pd,phot,time,sys
d=pd.read_parquet('m.parquet').reset_index(drop=True); d=d[d.dist>100].reset_index(drop=True); print(len(d),flush=True)
G=phot.Geo(); G.g=[g for g in G.g]; t=time.time()
a,b=np.radians(d.ra.values),np.radians(d.dec.values); U=np.c_[np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]
I=[];N=[]
for k,(n,W,f) in enumerate(G.g):
  s=int(n[1:5])
  if s>55: continue
  m=np.nonzero(U@G.v[k]>np.cos(np.radians(9.5)))[0]
  if not len(m): continue
  x,y=W.all_world2pix(d.ra.values[m],d.dec.values[m],0,quiet=True) if True else 0
  k2=(x>=46)&(x<=2089)&(y>=2)&(y<=2045); I.append(m[k2]); N.append(np.full(k2.sum(),s*100+int(n[6])*10+int(n[8])))
I=np.concatenate(I);N=np.concatenate(N); o=np.argsort(I,kind='stable'); I,N=I[o],N[o]
c=np.bincount(I,minlength=len(d)); d['nsec']=c; d['secs']=[' '.join(map(str,z)) for z in np.split(N,np.cumsum(c)[:-1])]
print(time.time()-t,np.percentile(c,[5,25,50,75,95]),(c==0).sum(),c.sum()); d.to_parquet('s.parquet')
