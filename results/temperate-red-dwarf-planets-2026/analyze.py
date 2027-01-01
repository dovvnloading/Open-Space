"""Counts, detection limits and known-planet recall from the committed tables.  python analyze.py  -> summary.json, completeness.csv, recall.csv"""
import gzip,json,os,numpy as np,pandas as pd
H=os.path.dirname(os.path.abspath(__file__))+'/'
d=pd.read_csv(H+'targets.csv.gz').set_index('ID',drop=False); R=[json.loads(l) for l in gzip.open(H+'search.jsonl.gz','rt')]
I=[]; top={}
for r in R:
  if r['status']!='searched': continue
  top[r['ID']]=r; i=r.get('inj')
  if not i: continue
  f=i.get('found'); k=i.get('rank'); I.append(dict(ID=r['ID'],rp=i['rp'],S=i['S'],P=i['P'],b=i['b'],searched=f is not None,hit=int(k is not None and f[k]['stat']>=7),stat=f[k]['stat'] if k is not None else 0.))
I=pd.DataFrame(I); I['R']=d.loc[I.ID].R.values; I['T']=d.loc[I.ID].Tmag.values
rb=[.8,1.,1.25,1.5,2.,2.5]; sb=[.25,.5,1.,1.5,2.5]; c=[]
for a,b in zip(rb[:-1],rb[1:]):
  for e,f in zip(sb[:-1],sb[1:]):
    m=(I.rp>=a)&(I.rp<b)&(I.S>=e)&(I.S<f); c.append(dict(rp_lo=a,rp_hi=b,S_lo=e,S_hi=f,n=int(m.sum()),recovered=int(I.hit[m].sum()),fraction=round(float(I.hit[m].mean()),3)))
C=pd.DataFrame(c); C.to_csv(H+'completeness.csv',index=False)
K=[x.split() for l in open(H+'known_toi.txt') if l[0]!='#' for x in l.strip().split(';')]; k=[]
for t,toi,P,disp in K:
  t,P=int(t),float(P)
  if t not in top: continue
  best=max((c for c in top[t]['peaks'] if abs(c['P']/P-1)<.003),key=lambda c:c['stat'],default=None); al=max((c for c in top[t]['peaks'] if any(abs(c['P']/(P*m)-1)<.003 for m in (.5,2,3,1/3))),key=lambda c:c['stat'],default=None)
  k.append(dict(ID=t,toi=toi,P=P,disp=disp,found=int(best is not None and best['stat']>=7),stat=round(best['stat'],2) if best else 0.,alias=int(best is None and al is not None and al['stat']>=7),dev=int(d.dev[t])))
k=pd.DataFrame(k); k.to_csv(H+'recall.csv',index=False)
s=dict(stars_in_sample=len(d),stars_searched=len(top),sectors=int(sum(len(r['sectors']) for r in top.values())),star_days=round(float(sum(r['days'] for r in top.values()))),errors=sum(r['status'][:5]=='error' for r in R),no_data=sum(r['status'][:2]=='no' for r in R),
 stars_real_ge7=sum(r['peaks'][0]['stat']>=7 for r in top.values() if r['peaks']),stars_inverted_ge7=sum(r['inverted'][0]['stat']>=7 for r in top.values() if r['inverted']),injections=int(I.searched.sum()),
 known_in_sample=len(k),known_found=int((k.found|k.alias).sum()),confirmed_in_sample=int(k.disp.isin(['CP','KP']).sum()),confirmed_found=int((k.found|k.alias)[k.disp.isin(['CP','KP'])].sum()))
json.dump(s,open(H+'summary.json','w'),indent=1); print(json.dumps(s,indent=1)); print(C.pivot_table(index=['rp_lo','rp_hi'],columns=['S_lo'],values='fraction')); print(k[(k.found|k.alias)==0].to_string())
