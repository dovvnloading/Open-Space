"""signals.png from folded.csv and ztf_385652257.csv.   python figure.py [fold]   ('fold' first rebuilds folded.csv from AWS, env HZ)"""
import sys,os,numpy as np,pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H=os.path.dirname(os.path.abspath(__file__))+'/'; INK,MUT,BLUE,ORG='#191919','#666666','#257de0','#f47230'
if 'fold' in sys.argv:
  import vet; F=pd.read_csv(H+'fits.csv'); T=pd.read_csv(H+'targets.csv.gz').set_index('ID',drop=False); o=[]
  for i,P in((32032816,8.14),(308267017,6.70)):
    q=F[(F.TIC==i)&((F.P-P).abs()<.05)].iloc[0]; r=T.loc[i]; Q=vet.curves(vet.load(r),vet.flux(r.Tmag)); t,x,e=[np.concatenate([z[k] for z in Q]) for k in(0,1,2)]; h=(t-q.t0)/q.P; h=(h-np.round(h))*q.P*24; b=np.arange(-6,6.01,1/3); j=np.digitize(h,b); w=1/e**2
    for k in range(1,len(b)): m=j==k; o.append(dict(TIC=i,hours=(b[k-1]+b[k])/2,change_ppt=1e3*(x[m]*w[m]).sum()/w[m].sum(),err_ppt=1e3/w[m].sum()**.5,n=int(m.sum())))
  pd.DataFrame(o).to_csv(H+'folded.csv',index=False,float_format='%.5g')
d=pd.read_csv(H+'folded.csv'); z=pd.read_csv(H+'ztf_385652257.csv'); plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':INK,'axes.labelcolor':MUT,'xtick.color':MUT,'ytick.color':MUT,'axes.edgecolor':'#d0d0d0'})
fig,a=plt.subplots(1,3,figsize=(13,4.3),dpi=130); fig.patch.set_facecolor('white')
for p,i,ti in((a[0],32032816,'New hot candidate\nTIC 32032816, every 8.14 days'),(a[1],308267017,'Recovered, Earth-like light\nTIC 308267017, every 6.70 days')):
  g=d[d.TIC==i]; p.axhline(0,c='#d0d0d0',lw=1); p.errorbar(g.hours,g.change_ppt,g.err_ppt,fmt='o',ms=6,c=BLUE,elinewidth=1.3,mec='white',mew=.6); p.set_title(ti,loc='left',fontsize=11,color=INK); p.set_ylabel('Change in brightness, parts per thousand')
p=a[2]; n=z[z.sep_arcsec.between(4.5,5.5)&(z.hours.abs()<12)]; p.axhline(0,c='#d0d0d0',lw=1); i=n.hours.abs()<.8; o=n[n.hours.abs()>1.5].groupby('object').flux.mean(); y=1e3*(n.flux/n.object.map(o)-1)
p.errorbar(n.hours[~i],y[~i],1e3*n.err[~i],fmt='o',ms=5,c='#b5b5b5',elinewidth=.8); p.errorbar(n.hours[i],y[i],1e3*n.err[i],fmt='o',ms=8,c=ORG,elinewidth=1.3,mec='white',mew=.6); p.annotate('all five exposures taken\nduring the dips are faint',(0.3,-95),(2.2,-128),fontsize=9,color=INK); p.set_ylim(-145,95); p.set_title('False alarm caught from the ground\nStar beside TIC 385652257, every 9.88 days',loc='left',fontsize=11,color=INK); p.set_ylabel('Change in brightness, parts per thousand')
for p in a: p.set_xlabel('Hours from the middle of the dip'); [p.spines[s].set_visible(False) for s in('top','right')]; p.grid(axis='y',c='#efefef',lw=.8); p.set_axisbelow(True)
plt.tight_layout(w_pad=2); plt.savefig(H+'signals.png',facecolor='white')
