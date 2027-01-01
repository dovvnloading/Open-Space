from review import *
c=pd.read_csv('cases.csv').set_index('case')
def ld(k): r=c.loc[k]; return r,pickle.load(open(f'cache/{int(r.TIC)}.pkl','rb')),15000*10**(-.4*(r.Tmag-10))
if __name__=='__main__':
  r,L,F=ld('C09'); Q=prepare(L,F); D=.75; Z=ser(Q,D); P,t0=3.349929586,2328.769258; ph=np.arange(0,1,.004); print('C09 depth vs phase',[(round(p,3),round(comb_(events(Z,P,t0+p*P))[0]*1e3,2),round(comb_(events(Z,P,t0+p*P))[2],1)) for p in np.r_[np.arange(-.01,.0101,.0025),np.arange(.5,.53,.0025)]])
  for a in(0,.514): p2=refine(Z,P,t0+a*P,D,2720); p2=refine(Z,*p2,D,8000); E=events(Z,*p2); print(a,'P,t0',p2,comb_(E)); I=diffimg(L,*p2,D,F); nb=pd.read_csv('nb_350933889.csv').head(6); print('pos',[(x.sep22,x.Tmag) for x in nb.itertuples()],sky(I,[(0,0)]+list(zip(nb.dE22,nb.dN22)),D)[1].round(1)); g=[(x,y) for x in np.arange(-12,12.1,1) for y in np.arange(-12,12.1,1)]; s=sky(I,g,D)[1]; w=np.exp(.5*(s**2-s.max()**2));w/=w.sum(); m=w@np.array(g); print('cen',m,np.sqrt(w@(np.array(g)-m)**2))
  for DD in(.34,.5,.75,1,1.4,2): Zd=ser(Q,DD,mult=4); print(DD,[np.round(comb_(events(Zd,P,t0+a*P)),5)[[0,2]] for a in(0,.514)])
  r,L,F=ld('C02'); Q=prepare(L,F); Z=ser(Q,2.8); P,t0=20.255288,2388.407652
  ph,M=scan(Z,P,t0,2.8); i=np.argsort(-M)[:12]; print('C02',[(round(ph[j]/P,3),round(M[j],1)) for j in i]); a=ph[np.argmax(np.where((ph>1)&(ph<P-1),M,-9))]; print(np.round(events(Z,P,t0),4)); print(np.round(events(Z,P,t0+a),4))
  # other strong dips anywhere
  for n,G,d,v in Z:
    s=d/np.sqrt(v); 
    while s.max()>3.2: j=s.argmax(); print(n[:5],'t',round(G[j],2),'s',round(s[j],1),'depth',round(d[j]*1e3,1),'phase',round(((G[j]-t0)/P)%1,3)); s[np.abs(G-G[j])<.3]=-9
    while s.min()>-9 and s.min()<-3.5 : break
