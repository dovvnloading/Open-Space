import numpy as np,pandas as pd,phot,time
t=time.time(); d=pd.read_pickle('md.pkl'); d=d[d.disposition.isna()|(d.disposition=='')].copy() if 0 else d[~d.disposition.isin(['SPLIT','DUPLICATE','ARTIFACT'])].copy()
gk=d.GAIAmag-d.Kmag; jk=d.Jmag-d.Kmag
print('ok plx',(d.plx/d.e_plx>15).mean())
d=d[(d.plx/d.e_plx>15)&(jk>0.55)&(jk<1.25)&(gk>2.9+0)&(d.Tmag-d.Kmag>1.7)&(d.Tmag-d.Kmag<4.6)].drop_duplicates('ID').reset_index(drop=True); print(len(d))
g=phot.Geo(); a,e=np.radians(d.ra.values),np.radians(d.dec.values); U=np.c_[np.cos(e)*np.cos(a),np.cos(e)*np.sin(a),np.sin(e)]
n1=np.zeros(len(d),int);n2=n1.copy();n3=n1.copy();new=n1.copy()
pma,pmd=np.nan_to_num(d.pmRA.values),np.nan_to_num(d.pmDEC.values)
for i,(n,W,f) in enumerate(g.g):
  k=np.nonzero(U@g.v[i]>np.cos(np.radians(9.5)))[0]
  if not len(k): continue
  s=int(n[1:5]); yr=18.58+(s-1)*27/365.25
  de=d.dec.values[k]+pmd[k]*yr/3.6e6; ra=d.ra.values[k]+pma[k]*yr/3.6e6/np.cos(e[k])
  try: x,y=W.all_world2pix(ra,de,0,quiet=True)
  except Exception as ex: print(n,ex); continue
  ok=(x>=49)&(x<=2086)&(y>=5)&(y<=2042); k=k[ok]
  (n1 if s<=26 else n2 if s<=55 else n3)[k]+=1
  if s>=105: new[k]+=1
d['n30'],d['n10'],d['n200'],d['nnew']=n1,n2,n3,new; d['nsec']=n1+n2+n3
F=15000*10**(-.4*(d.Tmag-10)); s1=np.sqrt((4*F+1900)/2880)/F; d['s1h']=s1
for S in (0.3,0.6,1.0,1.5,4):
  A=np.sqrt(d.L/S); P=365.25*np.sqrt(A**3/d.M); D=0.8*P/np.pi*(d.R*0.00465/A)*24
  for rp in (1.0,1.5,2.0): d[f'snr_{rp}_{S}']=(rp*0.00916/d.R)**2/s1*np.sqrt(D*d.nsec*21.0/P)
  d[f'P_{S}']=P; d[f'pt_{S}']=d.R*0.00465/A
d.to_pickle('mdc.pkl'); print(time.time()-t)
print(d.nsec.describe()); 
for c in ('snr_1.0_1.0','snr_1.5_0.3','snr_1.5_0.6','snr_1.5_1.0','snr_1.5_1.5','snr_2.0_0.6','snr_1.5_4'):
  print(c,[(th,int((d[c]>th).sum())) for th in (5,6,7,8,10,15)])
m=d[d['snr_1.5_1.0']>7]; print(m[['Tmag','R','nsec','nnew','P_1.0','P_0.3','plx']].describe())
