"""Draw tde2025aarm.png and unreported-flares.png from the committed tables (offline)."""
import json,os,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import analyze as A
D=A.D; BLUE,ORANGE,INK,MUTE,GRID='#257de0','#f47230','#1f1f1f','#6b6b6b','#e6e6e6'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.edgecolor':'#bdbdbd','axes.labelcolor':MUTE,'xtick.color':MUTE,'ytick.color':MUTE,'text.color':INK,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.color':GRID,'axes.axisbelow':True})
yr=lambda m:2000+(np.asarray(m,float)-51544.5)/365.25
W=pd.read_csv(D+'neowise.csv'); Q=pd.read_csv(D+'passes.csv'); F=pd.read_csv(D+'flares.csv').set_index('name'); S=pd.read_csv(D+'sources.csv').set_index('name'); J=json.load(open(D+'tde2025aarm.json'))
k=np.log(4.1/3.3526)/np.log(4.6028/3.3526); w41=lambda w:(309.54e6*10**(-.4*w.w1))**(1-k)*(171.787e6*10**(-.4*w.w2))**k
def aarm():
    n='WISEA J043212.40-052239.7'; f,(a,b)=plt.subplots(1,2,figsize=(12,4.8),gridspec_kw=dict(width_ratios=[1.15,1],wspace=.22)); w,q=W[W.name==n],Q[(Q.name==n)&(Q.det==5)]
    a.plot(yr(w.mjd),w41(w)/1e3,'o',ms=6,color='#8a8a8a',label='NEOWISE, interpolated to 4.1 µm'); a.errorbar(yr((q.mjd0+q.mjd1)/2),q.flux_uJy/1e3,yerr=q.err_uJy/1e3,fmt='o-',ms=8,lw=2,color=BLUE,label='SPHEREx, 3.8–4.4 µm'); a.axvline(yr(60949.2),color=INK,lw=1,ls=(0,(4,3))); a.text(yr(60949.2)-.12,14.6,'Flare discovered\n1 Oct 2025',ha='right',va='top',color=INK); a.set_ylim(0,18.5); a.set_xlabel('Year'); a.set_ylabel('Flux, mJy'); a.legend(frameon=False,loc='upper left'); a.set_title('The nucleus was steady for ten years, then tripled',loc='left',fontsize=11.5)
    l=np.linspace(1.9,5.1,200); m=4*np.pi*A.dl(.01368)**2
    b.plot(l,1.01368*1e36*10**.03/m*np.pi*A.bb(l/1.01368,560.)/(5.670374419e-8*560.**4)*1e29,lw=2,color=ORANGE); b.text(3.42,14.2,'Published dust model:\n560 K, from a 2.5 µm\nspectrum on day +96',ha='right',va='center')
    for p,o,t,xy in ((J['passes'][0],BLUE,'Days +76 to +92',(5.05,4.1)),(J['passes'][1],'#0f4a96','Days +263 to +281',(5.05,7.9))):
        x=[p[f'd{d}']['wavelength_um'] for d in (3,4,5,6)]; y=[p[f'd{d}']['excess_mJy'] for d in (3,4,5,6)]; e=[np.hypot(p[f'd{d}']['error_mJy'],.05*p[f'd{d}']['excess_mJy']) for d in (3,4,5,6)]
        s=np.array([A.bb(v,p['T_K']) for v in l]); u=np.array([A.bb(v,p['T_K']) for v in x]); b.plot(l,s*(np.array(y)*u/np.array(e)**2).sum()/(u**2/np.array(e)**2).sum(),lw=2,color=o); b.errorbar(x,y,yerr=e,fmt='o',ms=8,color=o,mec='white',mew=1.2); b.text(*xy,f"{t}\n{p['T_K']} K",ha='right',va='center')
    b.set_ylim(0,26); b.set_xlim(1.9,5.1); b.set_xlabel('Wavelength, µm'); b.set_ylabel('Flare light above the pre-flare level, mJy'); b.set_title('SPHEREx sees a tenth of the predicted light',loc='left',fontsize=11.5)
    f.savefig(D+'tde2025aarm.png',dpi=130,bbox_inches='tight',facecolor='white')
def grid():
    N=[n for n in S.index if S.reported[n]=='no' and S.cls[n]!='agn' and S.cls[n]!='rejected']; N=sorted(N,key=lambda n:-F.peak_over_wise[n]); f,ax=plt.subplots(5,4,figsize=(12,12.5),sharex=True,gridspec_kw=dict(hspace=.42,wspace=.18))
    for a,n in zip(ax.flat,N):
        w,q=W[W.name==n],Q[(Q.name==n)&(Q.det==5)&(Q.n>=5)]; b=F.wise_4um_uJy[n]; a.plot(yr(w.mjd),w41(w)/b,'o',ms=3.5,color='#8a8a8a'); a.errorbar(yr((q.mjd0+q.mjd1)/2),q.flux_uJy/b,yerr=q.err_uJy/b,fmt='o-',ms=6,lw=2,color=BLUE); a.set_ylim(0,F.peak_over_wise[n]*1.15); a.set_title(n.replace('WISEA ',''),loc='left',fontsize=10); a.set_xticks([2014,2018,2022,2026])
    for a in ax.flat[len(N):]: a.axis('off')
    h=[plt.Line2D([],[],marker='o',ls='',ms=5,color='#8a8a8a'),plt.Line2D([],[],marker='o',lw=2,ms=7,color=BLUE)]; f.legend(h,['NEOWISE, 2014–2024','SPHEREx at 4.1 µm, 2025–2026'],loc='upper left',bbox_to_anchor=(.115,.925),ncol=2,frameon=False); f.text(.062,.5,'Flux relative to the NEOWISE median',rotation=90,va='center',color=MUTE)
    f.savefig(D+'unreported-flares.png',dpi=110,bbox_inches='tight',facecolor='white'); print(len(N))
aarm(); grid()
