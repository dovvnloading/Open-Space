"""python collect.py IN_DIR OUT_DIR SAT: compact tables from the per-day scan files"""
import sys,json,glob,csv,os,collections
src,out,sat=sys.argv[1:]; os.makedirs(out,exist_ok=True); fs=sorted(glob.glob(f'{src}/**/G{sat}_*.json',recursive=True))
hist=collections.Counter(); days=[]; rows=[]
for f in fs:
    j=json.load(open(f)); h=j['hours']; d=j['day']; S=lambda i:sum(x[i] for x in h)
    days.append([d,S(1),S(2),S(3),S(4),S(5),S(6),S(7),S(8),sum(1 for x in h if x[1]>0),len(j['comps']),sum(c['dur']>30 for c in j['comps'])])
    for c in j['comps']:
        hist[(int(c['km']//50)*50,'>30s' if c['dur']>30 else '>=14s' if c['dur']>=14 else '<14s')]+=1
        if (c['dur']<=30 and c['km']>=300) or (c['km']>=400) or (c['dur']>=12 and c['km']>=100):
            q=c.get('cloud') or {}
            rows.append([d,c['h'],c['t0'],c['km'],c['dur'],c['loose_km'],c['loose_dur'],*c['p1'],*c['p2'],c['ng'],c['nf'],c['nterm'],c['gqbad'],q.get('f235'),q.get('btmax'),q.get('cells'),q.get('abi'),q.get('error')])
w=lambda n,h,r:csv.writer(open(f'{out}/{n}','w',newline=''),lineterminator='\n').writerows([h]+r)
w(f'days_G{sat}.csv',['day','files','files_failed','bytes','l2_flashes','l2_terminated','groups','events','l2_time_wrapped','hours_with_data','components_ge100km_or_5s','components_longer_30s'],days)
w(f'components_G{sat}.csv',['day','hour','t0_s','km','dur_s','loose_km','loose_dur_s','lat1','lon1','lat2','lon2','n_groups','n_l2','n_terminated','groups_flagged','frac_below_235K','bt_max_K','cells','abi_file','cloud_error'],rows)
w(f'histogram_G{sat}.csv',['km_bin_low','duration_class','components'],[[a,b,n] for (a,b),n in sorted(hist.items())])
print(len(fs),'days',len(rows),'rows')
