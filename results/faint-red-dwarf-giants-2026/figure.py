"""signals.png from candidates.csv, folded.csv.gz and shining.csv.   python figure.py [fold]   ('fold' first rebuilds shining.csv from AWS, env HZ)"""
import sys,os,numpy as np,pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H=os.path.dirname(os.path.abspath(__file__))+'/'; INK,MUT,BLUE,ORG='#191919','#666666','#257de0','#f47230'
if 'fold' in sys.argv:
  import vet2,types; r=types.SimpleNamespace(**pd.read_csv(H+'judged.csv').set_index('ID',drop=False).loc[289512022].to_dict()); s=pd.read_csv(H+'second_dip.csv').set_index('TIC').loc[289512022]; A=[q for _,q in vet2.curves(vet2.load(r),vet2.flux(r.T))]; t,x,e=[np.concatenate([q[k] for q in A]) for k in (0,1,2)]; o=[]
  for n,c in (('main dip',0.),('second dip',s.f_phase)):
    h=(t-r.t0_fit)/r.P_fit-c; h=(h-np.round(h))*r.P_fit*24; b=np.arange(-5,5.01,.5); j=np.digitize(h,b); w=1/e**2
    for k in range(1,len(b)): m=j==k; o.append(dict(which=n,hours=(b[k-1]+b[k])/2,change_ppt=1e3*(x[m]*w[m]).sum()/w[m].sum(),err_ppt=1e3/w[m].sum()**.5,n=int(m.sum())))
  pd.DataFrame(o).to_csv(H+'shining.csv',index=False,float_format='%.5g')
c=pd.read_csv(H+'candidates.csv'); f=pd.read_csv(H+'folded.csv.gz'); J=pd.read_csv(H+'judged.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'text.color':INK,'axes.labelcolor':MUT,'xtick.color':MUT,'ytick.color':MUT,'axes.edgecolor':'#d0d0d0'})
fig,A=plt.subplots(3,5,figsize=(14,8.4),dpi=130); fig.patch.set_facecolor('white'); A=A.ravel()
def dress(p,t,s): p.set_title(t,loc='left',fontsize=9.5,color=INK,pad=17); p.text(0,1.025,s,transform=p.transAxes,fontsize=8,color=MUT); [p.spines[k].set_visible(False) for k in ('top','right')]; p.grid(axis='y',c='#efefef',lw=.8); p.set_axisbelow(True)
for p,r in zip(A,c.itertuples()):
  g=f[(f.gaia==r.gaia)&(f.hours.abs()<4.2)]; k=np.round(g.hours*2)/2; w=1/g.err**2; W=w.groupby(k).sum(); x=(g.hours*w).groupby(k).sum()/W; y=(g.flux*w).groupby(k).sum()/W
  p.axhline(0,c='#d0d0d0',lw=1); m=f[f.gaia==r.gaia]; p.plot(m.hours,100*m.model,c='#b5b5b5',lw=1.6); p.errorbar(x,100*y,100/W**.5,fmt='o',ms=4.5,c=BLUE,elinewidth=1,mec='white',mew=.5); p.set_xlim(-4.2,4.2)
  e=r.radius_jup*11.209; dress(p,f'TIC {r.TIC}',f"{r.period:.3g} days, {r.radius_jup:.2f} Jupiters wide" if e>6.5 else f"{r.period:.3g} days, {e:.1f} Earths wide")
p=A[14]; d=pd.read_csv(H+'shining.csv'); d=d[d.which=='second dip']; p.axhline(0,c='#d0d0d0',lw=1); p.errorbar(d.hours,d.change_ppt/10,d.err_ppt/10,fmt='o',ms=4.5,c=ORG,elinewidth=1,mec='white',mew=.5); p.set_xlim(-4.2,4.2); dress(p,'Rejected: TIC 289512022','its second dip, so the companion shines')
for p in A[10:]: p.set_xlabel('Hours from mid-dip')
for p in A[::5]: p.set_ylabel('Change in brightness, %')
plt.tight_layout(w_pad=1.2,h_pad=1.6); plt.savefig(H+'signals.png',facecolor='white')
