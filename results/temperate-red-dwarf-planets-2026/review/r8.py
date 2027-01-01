from r3 import *
import r6
r,L,F=ld('C03'); Q=prepare(L,F); P0,t0=7.220089,2844.141833; S=r6.flat(Q); T=1872
o=r6.srch.search(S,r.M/r.R**3,p0=1.2,p1=20.,ntop=4,T=T)[0]; P,t=o['P'],o['t0']; Z=ser(Q,.75); E=events(Z,P,t); print('second signal',P,t,comb_(E),len(E),'t14max',t14(P,r.M,r.R)); print([(int(u),round(comb_(E[E[:,3]==u])[2],1)) for u in np.unique(E[:,3])]); print('fit',trapfit(Q,P,t,t14(P,r.M,r.R)))
ph,M=scan(Z,P,t,.75); far=np.minimum(ph,P-ph)>.1; print('other phases',M[far].max(),M[far].min(),'half',comb_(events(Z,P,t+P/2))[2],'oddeven',[round(comb_(E[E[:,0]%2==j])[0]*1e3,2) for j in(0,1)])
nb=pd.read_csv('nb_286201103.csv').head(9); I=diffimg(L,P,t,.75,F); g=[(x,y) for x in np.arange(-25,25.1,1.5) for y in np.arange(-25,25.1,1.5)]; s=sky(I,g,0)[1]; w=np.exp(.5*(np.clip(s,0,None)**2-s.max()**2)); w/=w.sum(); m=w@np.array(g); print('cen',m,np.sqrt(w@(np.array(g)-m)**2),sky(I,[(0,0)]+list(zip(nb.dE22,nb.dN22)),0)[1].round(1),nb.sep22.round(1).tolist())
# 7.22 d signal with the 1.7147 d signal masked, and how many events coincide
Q2=[]
for n,t_,x,e,i in Q: m=np.abs((t_-t)/P-np.round((t_-t)/P))*P>.03; Q2.append((n,t_[m],x[m],e[m],i))
E2=events(ser(Q2,1.),P0,t0); print('7.22 d after masking',comb_(E2),len(E2)); E1=events(ser(Q,1.),P0,t0); dd=np.abs((E1[:,4]-t)/P-np.round((E1[:,4]-t)/P))*P*24; print('coincident events',int((dd<1.2).sum()),'of',len(E1))
# sectors off the best season for C10 duration; leave-half-out significances for the marginal ones
for k in('C05','C15','C07','C16','C10'):
  r,L,F=ld(k); res=json.load(open(f'res_{k}.json')); Q=prepare(L,F); T=res['baseline']; h=len(Q)//2
  for A,B,l in((Q[:h],Q[h:],'fit 1st->test 2nd'),(Q[h:],Q[:h],'fit 2nd->test 1st')):
    p=refine(ser(A,r.duration_h),res['P'],res['t0'],r.duration_h,T); print(k,l,round(comb_(events(ser(B,r.duration_h),*p))[2],1),end=' | ')
  print()
