"""How far from its star does the dimming of a known planet appear?  python position_yardstick.py in.csv out.csv  (env HZ; columns ID,P,t0,D,TOI)"""
import sys,pandas as pd,vet,characterize as c
from concurrent.futures import ProcessPoolExecutor
def one(a):
  r,P,t0,D,toi=a
  try: return dict(ID=int(r.ID),TOI=toi,P=P,Tmag=r.Tmag,**c.position(c.stack(vet.load(r),P,t0,D)))
  except Exception as e: return dict(ID=int(r.ID),TOI=toi,error=repr(e)[:80])
if __name__=='__main__':
  d=pd.read_csv(vet.HERE+'/targets.csv.gz').set_index('ID',drop=False); x=pd.read_csv(sys.argv[1]); vet.G()
  with ProcessPoolExecutor(4) as ex: pd.DataFrame(list(ex.map(one,[(d.loc[int(q.ID)],q.P,q.t0,q.D,q.TOI) for q in x.itertuples()]))).to_csv(sys.argv[2],index=False,float_format='%.6g')
