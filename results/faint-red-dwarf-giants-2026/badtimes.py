"""Half-hours when many stars on one detector dip or brighten together.  python badtimes.py OUT.npz
60 random sample stars per sector and detector; a half-hour is bad when over 6% of them fall below -2.5 sigma
or their mean is over 0.6 sigma from zero."""
import sys,os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'): os.environ[k]='1'
import numpy as np,pyarrow.parquet as pq,tg,wide,collections,time
from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor
H=os.path.dirname(os.path.abspath(__file__)); N=60
def one(a):
  c,I,T=a; o=[]
  with ThreadPoolExecutor(10) as p:
    for k in range(0,len(I),30):
      o+=[(x,t) for x,t in zip(p.map(lambda i:tg.get(int(i),c),I[k:k+30]),T[k:k+30]) if x is not None]
      if len(o)>=N: break
  Z=collections.defaultdict(list)
  for x,t in o[:N]:
    q=tg.prep(x,15000*10**(-.4*(t/1e3-10)),bad=False)
    if q:
      z=q[1]/np.maximum(q[2],wide.mad(q[1]))
      for b,v in zip(np.floor(q[0]/wide.STEP).astype(int),z): Z[b].append(v)
  B=[b for b,v in Z.items() if len(v)>=12 and (np.mean(np.array(v)<-2.5)>.06 or abs(np.mean(np.clip(v,-4,4)))>max(.6,3.5/len(v)**.5))]
  return c,len(o[:N]),np.array(sorted(B)),len(Z)
if __name__=='__main__':
  d=pq.read_table(H+'/targets.parquet',columns=['source_id','T','secs']).to_pandas(); d=d.sample(frac=1,random_state=11); t=time.time()
  s=np.concatenate(d.secs.values); i=np.repeat(np.arange(len(d)),d.secs.map(len)); J=[]
  for c in np.unique(s): k=i[s==c][:600]; J.append((int(c),d.source_id.values[k],d['T'].values[k]))
  with ProcessPoolExecutor(4) as ex: R=list(ex.map(one,J,chunksize=2))
  np.savez_compressed(sys.argv[1],**{f'c{c}':b.astype('i4') for c,n,b,_ in R}); print(len(J),'detectors',sum(n==0 for _,n,_,_ in R),'without files; share of half-hours dropped',sum(len(b) for *_,b,_ in R)/max(sum(k for *_,k in R),1),round(time.time()-t))
