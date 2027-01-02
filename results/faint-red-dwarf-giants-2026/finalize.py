"""Final tables.   python finalize.py   (offline; reads the files next to it)
Writes signals.csv (all 255 survivors of the second selection with one outcome each), candidates.csv, recall.csv, completeness.csv, summary.json."""
import os,json,numpy as np,pandas as pd
H=os.path.dirname(os.path.abspath(__file__))+'/'; R=lambda f,**k:pd.read_csv(H+f,**k); RE=11.209
def near(t,g,P,c='P',tol=.003,mult=(1,)):
  w=t[t.gaia==g]; w=w[np.min([np.abs(w[c]/P/m-1) for m in mult],0)<tol] if len(w) else w; return w.iloc[0] if len(w) else None
def main():
  j=R('judged.csv'); pr=R('prior.csv'); nb=R('neighbours.csv'); zm=R('ztf_model.csv'); v=R('vetted.csv.gz').rename(columns={'id':'gaia'}); toi=R('known_toi.csv').rename(columns={'source_id':'gaia'}); sd=R('second_dip.csv').set_index('TIC'); sp=R('spin.csv').set_index('TIC'); O=[]
  for r in j.to_dict('records'):
    g,P,t=r['gaia'],r['P'],int(r['ID']); p=near(pr,g,P,tol=1e-4); n=near(nb,g,P,tol=1e-3); z=near(zm,g,P); k=near(toi,g,P,mult=(1,2,.5)); q=near(v[v.sign==r['sign']],g,P)
    o=dict(TIC=t,gaia=g,sign=r['sign'],ra=r['ra'],dec=r['dec'],Tmag=r['T'],period=r['P_fit'],period_err=r['P_err'],mid_dip=r['t0_fit'],mid_dip_err=r['t0_err'],radius_jup=r['rp_rjup'],radius_err=r['rp_err'],impact=r['b'],impact_err=r['b_err'],light=r['S'],star_radius=r['R'],star_mass=r['M'],star_teff=r['Teff'],distance_pc=1e3/r['parallax'],dips=r['events'],sectors=r['sectors'],sigma=r['stat'],late_test=r['tested'],late_sigma=q.ho_sig if q is not None else np.nan,depth_ppt=1e3*r['depth_box'],second_telescope=r['second_telescope'],ground_ratio=z.all_scale if z is not None else np.nan,ground_ratio_err=z.all_err if z is not None else np.nan,ground_sigma=z.all_sigma if z is not None else np.nan)
    m=n.worst_margin if n is not None else np.nan; off=n.off_better if n is not None else 0.; o['neighbour_margin']=m; rep=''; out=''; L=p.lists if p is not None and isinstance(p.lists,str) else ''
    if r['sign']<0: out='upside-down control'
    elif k is not None: out='on NASA\'s list'; rep=f'TOI-{k.toi}'
    elif t==237228513: out='reported before'; rep='community candidate on ExoFOP'
    elif L or (p is not None and (p.knowles or p.ultrasat)): out='reported before'; rep='; '.join(x for x in (L,'arXiv list (Knowles)' if p.knowles else '','ULTRASAT target list' if p.ultrasat else '') if x)
    elif t in sd.index and min(sd.f_sigma[t],sd.ap_sigma[t]+.8)>4.5: out='companion shines'
    elif t in sp.index and sp.tess_spin_strength[t]>24 and min(abs(sp.ratio[t]-1),abs(sp.ratio[t]/2-1))<.0151: out='star spins in step with the orbit'
    elif not r['rp_rjup']<=1.5: out='too large for a planet'
    elif r['second_telescope']=='not seen' or (z is not None and z.all_scale+3*z.all_err<1 and z.all_sigma<3 and r['second_telescope']!='seen'): out='second telescope sees no such dip'
    elif r['second_telescope']=='seen, other depth': out='second telescope disagrees on depth'
    elif m<-3: out='light missing from a neighbour'
    elif (q is not None and q.sec>4.5) or r['sec_sigma']>4.5: out='companion shines'
    elif r['stat']<7.5: out='too weak'
    elif r['tested']=='held-out passed' and r['rp_rjup']<1.25 and not m<3 and (off<4.5 or r['second_telescope']=='seen'): out='strong candidate' if r['second_telescope']=='seen' else 'candidate'
    else: out='lead'
    o['outcome']=out; o['reported_by']=rep; O.append(o)
  d=pd.DataFrame(O); rank={k:i for i,k in enumerate(['strong candidate','candidate','lead','companion shines','star spins in step with the orbit'])}; d['k']=d.outcome.map(rank).fillna(9); d=d.sort_values(['k','outcome','light']).drop(columns='k'); d.to_csv(H+'signals.csv',index=False,float_format='%.7g')
  c=d[d.outcome.isin(['strong candidate','candidate'])]; jj=j.set_index('ID'); jj['secdep']=sd.f_depth.reindex(jj.index); c=c.assign(radius_earth=c.radius_jup*RE,spin_days=[sp.tess_spin_days[t] if sp.tess_spin_strength[t]>30 else np.nan for t in c.TIC],strongest_second_dip_sigma=[sd.f_sigma[t] for t in c.TIC],second_dip_limit_ppt=[sd.f_limit[t] for t in c.TIC],small_star_ruled_out=[bool(max(sd.f_limit[t],jj.secdep[t])<1e3*.6*jj.glow_star[t]*min(1,jj.depth_box[t]/jj.k[t]**2)) for t in c.TIC]); c.to_csv(H+'candidates.csv',index=False,float_format='%.7g')
  s=pd.read_parquet(H+'stars.parquet'); pk=pd.read_parquet(H+'peaks.parquet'); f=pd.read_parquet(H+'first.parquet'); u=[]
  for r in toi[toi.gaia.isin(s.id)].itertuples():
    a=pk[(pk.id==r.gaia)&(pk['sign']==1)]; b=f[(f.id==r.gaia)&(f['sign']==1)]; w=v[(v.gaia==r.gaia)&(v['sign']==1)]; hit=lambda t,c='P':bool(len(t) and (np.min([np.abs(t[c]/r.P/m-1) for m in (1,2,.5,3,1/3)],0)<.004).any()); w=w[np.min([np.abs(w.P/r.P/m-1) for m in (1,2,.5,3,1/3)],0)<.004] if len(w) else w
    u.append(dict(toi=r.toi,disposition=r.disp,period=r.P,Tmag=r.T,radius_earth=r.rp,sectors=int(s.ns[s.id==r.gaia].iloc[0]),star_strongest=float(s.top[s.id==r.gaia].iloc[0]),found=hit(a),first_selection=hit(b),late_sigma=w.ho_sig.iloc[0] if len(w) else np.nan))
  u=pd.DataFrame(u).sort_values('toi'); u.to_csv(H+'recall.csv',index=False,float_format='%.6g')
  i=pd.read_parquet(H+'injections.parquet'); i['ok']=(i.stat>=7.5)&(i.Pf.notna()); i['rb']=pd.cut(i.rp,[3,5,7,9,11,14]); i['pb']=pd.cut(i.P,[.8,2,5,10,20,38]); y=i.groupby(['rb','pb'],observed=True).ok.agg(['size','sum']).reset_index(); y=pd.DataFrame(dict(radius_from=[x.left for x in y.rb],radius_to=[x.right for x in y.rb],period_from=[x.left for x in y.pb],period_to=[x.right for x in y.pb],planted=y['size'],found=y['sum'],share=y['sum']/y['size'])); y.to_csv(H+'completeness.csv',index=False,float_format='%.5g')
  w=v.copy(); w['late']=w.ho_sig.notna(); S=dict(stars_in_sample=len(pd.read_parquet(H+'targets.parquet',columns=['source_id'])),stars_with_data=len(s),star_sectors=int(s.ns.sum()),stars_searched_upside_down=int((s.top_inv>0).sum()),first_real=int((f['sign']==1).sum()),first_upside_down=int((f['sign']==-1).sum()),second_real=int((j['sign']==1).sum()),second_upside_down=int((j['sign']==-1).sum()),upside_down_max_sigma=float(j[j['sign']==-1].stat.max()),candidates_min_sigma=float(c.sigma.min()),planted=len(i),planted_found=int(i.ok.sum()),toi_with_data=len(u),toi_found=int(u.found.sum()),toi_first=int(u.first_selection.sum()),outcomes=d.outcome.value_counts().to_dict())
  json.dump(S,open(H+'summary.json','w'),indent=1); return d,c,u,y,S
if __name__=='__main__':
  d,c,u,y,S=main(); print(json.dumps(S,indent=1)); print(c[['TIC','outcome','period','radius_jup','radius_err','light','distance_pc','sigma','ground_ratio','ground_sigma','dips','sectors']].round(3).to_string()); print(d[d.outcome.isin(['lead','too weak','companion shines','star spins in step with the orbit'])][['TIC','outcome','period','radius_jup','light','sigma','ground_sigma','neighbour_margin','late_test']].round(2).to_string()); print(u.to_string()); print(y.pivot_table(index='radius_from',columns='period_from',values='share').round(3))
