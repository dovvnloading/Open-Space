import sys,os,pickle,time
os.environ['HZ']='/home/user/hz'
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'): os.environ[k]='1'
C='/home/claude/open-space/results/temperate-red-dwarf-planets-2026'; sys.path.insert(0,C)
import pandas as pd,vet
from concurrent.futures import ProcessPoolExecutor
T=pd.read_csv(C+'/targets.csv.gz').set_index('ID',drop=False)
def go(i):
  f=f'/home/user/hz/review/cache/{i}.pkl'
  if os.path.exists(f): return i,'have'
  t=time.time()
  try: L=vet.load(T.loc[i]); pickle.dump(L,open(f+'.tmp','wb'),protocol=4); os.rename(f+'.tmp',f); return i,len(L),round(time.time()-t)
  except Exception as e: return i,repr(e)[:200]
if __name__=='__main__':
  c=pd.read_csv('cases.csv').drop_duplicates('TIC').sort_values('nsec')
  t0=time.time(); vet.G(); print('geo',time.time()-t0,flush=True)
  with ProcessPoolExecutor(3) as ex:
    for r in ex.map(go,c.TIC): print(r,round(time.time()-t0),flush=True)
