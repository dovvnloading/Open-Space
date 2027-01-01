import sys; sys.path.insert(0,'/home/claude/open-space/results/temperate-red-dwarf-planets-2026')
import pandas as pd,numpy as np,neighbours as N
from concurrent.futures import ThreadPoolExecutor
T=pd.read_csv('/home/claude/open-space/results/temperate-red-dwarf-planets-2026/targets.csv.gz').set_index('ID')
def go(i):
  r=T.loc[i]; y=22.; cd=np.cos(np.radians(r.dec)); d=N.neighbours(r.ra,r.dec,75); d=d[d.ID!=i].copy()
  # offsets at epoch ~2022, from the target's position then (vet.load places the PRF there)
  d['dE22']=d.dE+(d.pmRA.fillna(0)-r.pmRA)*y/1e3; d['dN22']=d.dN+(d.pmDEC.fillna(0)-r.pmDEC)*y/1e3; d['sep22']=np.hypot(d.dE22,d.dN22); d.sort_values('sep22').to_csv(f'/home/user/hz/review/nb_{i}.csv',index=False); return i,len(d),d.sort_values('sep22')[['ID','sep22','Tmag','disposition','plx']].head(4).values.tolist(),(r.pmRA,r.pmDEC,r.plx)
N.parts()
with ThreadPoolExecutor(6) as ex:
  for x in ex.map(go,pd.read_csv('/home/user/hz/review/cases.csv').TIC.unique()): print(x,flush=True)
