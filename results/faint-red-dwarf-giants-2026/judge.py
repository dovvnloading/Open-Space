"""Third selection, rules 1 to 3.  python judge.py   reads third.csv, fits.csv, ztf.csv; writes judged.csv"""
import os,numpy as np,pandas as pd
H=os.path.dirname(os.path.abspath(__file__))+'/'
# brightness in the TESS band of a main-sequence star of a given radius (Pecaut and Mamajek 2013, updated table)
RS=[.102,.114,.12,.137,.160,.196,.25,.30,.37,.44,.50,.59]; MT=[14.3,13.6,12.75,11.95,11.5,10.8,10.0,9.4,8.9,8.4,8.0,7.3]
def glow(rp,T,plx):
  """share of the system's light from a star as wide as the companion, were it a star"""
  r=max(rp*.10276,.102); return 10**(-.4*(np.interp(r,RS,MT)-(T+5*np.log10(plx/100))))
def main():
  a=pd.read_csv(H+'third.csv'); f=pd.read_csv(H+'fits.csv'); z=pd.read_csv(H+'ztf.csv'); a['Pk']=a.P.round(3); f=f.rename(columns={'P':'P_fit','t0':'t0_fit'}); f['Pk']=f.P_fit.round(3) if 'P_fit' in f else 0
  # the fit keeps one row per star and orbit; match on the nearest period
  f['depth_box']=f.pop('depth'); o=[]
  for r in a.to_dict('records'):
    q=f[f.gaia==r['gaia']]; q=q.iloc[[np.argmin(np.abs(q.P_fit.fillna(0)/r['P']-1))]] if len(q) else q; d=dict(r); d.update({k:v for k,v in (q.iloc[0].to_dict() if len(q) else {}).items() if k not in('gaia','Pk')})
    y=z[(z.gaia==r['gaia'])&((z.P/r['P']-1).abs()<1e-5)]; on=y[y.sep<1.5] if 'sep' in y else y
    for k,n in (('all','z'),('g','zg'),('r','zr')):
      w=on[on['filter']==k] if 'filter' in on else on
      if len(w): w=w.iloc[0]; d.update({n:w.dimming,n+'_err':w.err,n+'_sig':w.sigma,n+'_n':w.in_dip,n+'_omax':w.other_max,n+'_osd':w.other_sd})
    w=y[(y.sep>=1.5)&(y['filter']=='all')&(y.in_dip>0)] if 'sep' in y else y
    if len(w): w=w.sort_values('sigma').iloc[-1]; d.update(nb_sep=w.sep,nb_dim=w.dimming,nb_sig=w.sigma)
    o.append(d)
  d=pd.DataFrame(o); dep=d.depth_box; s=np.maximum(d.z_osd.fillna(1),1)
  d['z_expect']=dep/(d.z_err*s); d['z_sigma']=d.z/(d.z_err*s); d['z_ratio']=d.z/dep; d['z_ratio_err']=d.z_err*s/dep
  seen=(d.z_sigma>=3)&(d.z>d.z_omax*d.z_err*.999); d['second_telescope']=np.select([seen&((d.z_ratio-1).abs()<np.maximum(3*d.z_ratio_err,.35)),seen,(d.z_expect>=4)],['seen','seen, other depth','not seen'],'no power')
  d['colour_sigma']=(d.zg-d.zr)/np.hypot(d.zg_err*np.maximum(d.zg_osd,1),d.zr_err*np.maximum(d.zr_osd,1))
  d['glow_star']=[glow(r,t,p) for r,t,p in zip(d.rp_rjup.fillna(1),d['T'],d.parallax)]; full=(dep/(d.k**2)).clip(upper=1); d['sec_max']=np.maximum(d.sec50,0)+2*d.sec50_err; d['star_excluded']=d.sec_max<.6*d.glow_star*full; d['sec_sigma']=d.sec50/d.sec50_err
  d['odd_sigma']=(d.odd-d.even).abs()/np.hypot(d.odd_err,d.even_err); d.drop(columns='Pk').to_csv(H+'judged.csv',index=False,float_format='%.7g'); return d
if __name__=='__main__':
  d=main(); r=d[d['sign']==1]; print(len(d),d.error.notna().sum() if 'error' in d else 0); print(r.second_telescope.value_counts()); print(pd.cut(r.rp_rjup,[0,.5,1,1.25,1.5,2,9]).value_counts().sort_index()); print(pd.crosstab(pd.cut(r.rp_rjup,[0,.5,1,1.25,1.5,2,9]),[r.second_telescope])); print(d[d['sign']==-1][['gaia','P','rp_rjup','second_telescope','z_sigma']])
