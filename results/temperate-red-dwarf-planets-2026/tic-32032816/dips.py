"""The dips of TIC 32032816 one way after another: seasons, odd/even, every other phase, timing, window length, activity, more planets.
python dips.py  (env HZ)  -> dips.json, dips_events.csv"""
import sys,os,json; H=os.path.dirname(os.path.abspath(__file__))+'/'; sys.path.insert(0,H+'..')
import numpy as np,pandas as pd,vet,srch
from astropy.timeseries import LombScargle
I=32032816; r=pd.read_csv(H+'../targets.csv.gz').set_index('ID',drop=False).loc[I]; f=pd.read_csv(H+'../fits.csv'); f=f[f.TIC==I].iloc[0]; P,t0,D=f.P,f.t0,1.4; vet.G(); L=vet.load(r,pix=False); F=vet.flux(r.Tmag); Q=vet.curves(L,F); o={}
E=vet.at(Q,P,t0,D); d=lambda E:dict(n=len(E),ppt=vet.dep(E)*1e3,err=vet.err(E)*1e3,sigma=vet.dep(E)/vet.err(E)); t=t0+E[:,0]*P; pd.DataFrame(dict(epoch=E[:,0].astype(int),btjd=t,depth_ppt=E[:,1]*1e3,err_ppt=1e3/np.sqrt(E[:,2]))).to_csv(H+'dips_events.csv',index=False,float_format='%.6g')
o['all']=d(E); o['seasons']=[dict(from_btjd=float(t[m].min()),to_btjd=float(t[m].max()),**d(E[m])) for a,b in((1300,1700),(2000,2450),(2900,3250),(3650,4050)) for m in[(t>a)&(t<b)] if m.any()]
S=o['seasons']; w=np.array([1/s['err']**2 for s in S]); y=np.array([s['ppt'] for s in S]); o['season_chi2']=float((w*(y-(w*y).sum()/w.sum())**2).sum()); k=E[:,0].astype(int)%2==1; o['odd'],o['even']=d(E[k]),d(E[~k]); z=(E[:,1]-vet.dep(E))*np.sqrt(E[:,2]); o['event_chi2_dof']=float((z**2).sum()/(len(E)-1)); o['largest_event_outlier_sigma']=float(np.abs(z).max())
for D2 in(1.,1.4,2.):
  p=np.arange(0,1,D2/24/P/4); M=np.array([srch.mes(vet.at(Q,P,t0+q*P,D2)) for q in p]) if 0 else None
Sx=srch.ses(Q,D/24); p=np.arange(0,1,D/24/P/4); X=[srch.evaluate(Q,P,t0+q*P,D/24,Sx) for q in p]; sg=np.array([srch.mes(e) for e in X]); dp=np.array([vet.dep(e) for e in X])*1e3; er=np.array([vet.err(e) for e in X])*1e3; far=np.minimum(p,1-p)*P>1.2*D/24; j=int(np.argmax(np.where(far,sg,-9))); o['other_phases']=dict(n=int(far.sum()),max_sigma=float(sg[j]),at=float(p[j]),std=float(sg[far].std()),secondary_3sigma_limit_ppt=float(3*np.median(er[far])),half_phase_ppt=float(dp[np.argmin(abs(p-.5))]),half_phase_err=float(er[np.argmin(abs(p-.5))]))
T=[]   # timing by season: slide the box
for s in S:
  q=[z for z in Q if z[0][0]>s['from_btjd']-30 and z[0][-1]<s['to_btjd']+30]; Sq=srch.ses(q,D/24); g=np.arange(-.08,.0801,.0035); v=np.array([(lambda e:vet.dep(e)**2*np.sign(vet.dep(e))*e[:,2].sum())(srch.evaluate(q,P,t0+x,D/24,Sq)) for x in g]); u=np.exp((v-v.max())/2); m=(g*u).sum()/u.sum(); T.append(dict(season_mid=(s['from_btjd']+s['to_btjd'])/2,shift_min=float(m*1440),err_min=float(np.sqrt(((g-m)**2*u).sum()/u.sum())*1440)))
o['timing']=T; o['windows']={str(wn):d(vet.at(vet.curves(L,F,win=wn),P,t0,D)) for wn in(.5,.75,1.,1.5,2.)}; o['aperture']=d(vet.at(vet.curves(L,F,key='ap'),P,t0,D)); o['upside_down_best_other']=float(-sg[far].min())
# activity: rotation from each sector's raw flux, flares
fl=0; days=0; pw=[]; fr=1/np.exp(np.linspace(np.log(.1),np.log(13),6000))
for n,x,yy,q in L:
  g=(q['bk']<np.median(q['bk'])+6*srch.mad(q['bk']))&(q['chi']<np.median(q['chi'])+6*srch.mad(q['chi'])); a,b=q['t'][g],q['f'][g]/F; b=b-np.polyval(np.polyfit(a-a[0],b,1),a-a[0]); s=srch.mad(b); k=np.abs(b)<5*s; pw.append(LombScargle(a[k],b[k]).power(fr)); days+=len(a)*np.median(np.diff(a))
  hi=b>5*s; fl+=int(((hi[1:-1])&(hi[2:])&~hi[:-2]).sum())
W=np.mean(pw,0); i=np.argsort(W)[::-1]; pk=[]
for c in i:
  if all(abs(np.log(fr[c]/q0))>.05 for q0,_ in pk): pk.append((fr[c],W[c]))
  if len(pk)==5: break
o['rotation_peaks']=[dict(period_d=float(1/a),mean_power=float(b)) for a,b in pk]; o['flares']=fl; o['days']=float(days)
json.dump(o,open(H+'dips.json','w'),indent=1); print(json.dumps(o,indent=0)[:6500])
