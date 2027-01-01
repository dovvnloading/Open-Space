"""C13 re-detection attempts, C07/C11 centroid split, blind own search (real vs upside-down) for each star around all periods"""
from r3 import *
import srch
if __name__=='__main__':
  r,L,F=ld('C13'); Q0=vet_Q=[]
  import vet
  P,t0,D=r.period_d,r.t0_BTJD,r.duration_h
  for lab,Q in(('team prep',vet.curves(L,F)),):
    E=vet.at(Q,P,t0,D); print(lab,srch.mes(E),vet.dep(E)*1e3,len(E)); print([ (s[3]) for s in Q][:12])
    S=srch.ses(Q,D/24); ph=np.arange(0,1,.004); m=np.array([srch.mes(srch.evaluate(Q,P,t0+a*P,D/24,S)) for a in ph]); i=np.argsort(-m)[:14]; print('other phases',[(round(ph[j],3),round(m[j],1)) for j in i], 'min',m.min(),'std',m.std())
    print('0.2 phase harmonics',[round(srch.mes(srch.evaluate(Q,P,t0+a*P/5,D/24,S)),1) for a in range(5)])
  # own detrending, no harmonic removal
  Q=[]
  for n,x,y,q in L:
    z=clean(q,q['f'].astype(float),F)
    if z: Q.append((n,)+z+([],))
  for DD,mu in((1.4,3.),(1.4,5.),(2.8,2.),(4,2.)): Z=ser(Q,DD,mult=mu); print('no harmonics',DD,mu,np.round(comb_(events(Z,P,t0))[2],2),[round(comb_(events(Z,P,t0+a*P/5))[2],1) for a in range(5)])
  for k in('C07','C11','C12'):
    r,L,F=ld(k); res=json.load(open(f'res_{k}.json')); P,t0=res['P'],res['t0']; I=diffimg(L,P,t0,r.duration_h,F); g=[(x,y) for x in np.arange(-25,25.1,1.5) for y in np.arange(-25,25.1,1.5)]
    h=len(I)//2
    for lab,J in(('first half',I[:h]),('second half',I[h:])):
      s=sky(J,g,0)[1]; w=np.exp(.5*(np.clip(s,0,None)**2-s.max()**2)); w/=w.sum(); m=w@np.array(g); print(k,lab,'cen',m.round(1),np.sqrt(w@(np.array(g)-m)**2).round(1),'snr',s.max().round(1))
