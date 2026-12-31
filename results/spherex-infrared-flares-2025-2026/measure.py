"""Final photometry of the shortlisted sources: every SPHEREx exposure in detectors 3-6 at the catalogue position, with eight
control positions 30 arcsec away in the same images. usage: measure.py sources.csv OUT.csv.gz (needs index.csv from index.py)"""
import sys,numpy as np,pandas as pd,multiprocessing as mp
from forced import *; import forced as F
from persistence import first_flags
def job(r):
    O=[]
    for d in (3,4,5,6):
        T=forced(r['ra'],r['dec'],d,ctl=True,workers=16); C=np.stack(T.ctl.values); T=T.drop(columns=['ctl','bg','err'],errors='ignore'); T.insert(0,'name',r['name'])
        for i in range(8): T[f'k{i+1}']=C[:,i]
        O.append(T)
    return pd.concat(O)
if __name__=='__main__':
    S=pd.read_csv(sys.argv[1]); I=F.index().sort_values('mjd'); first=set(I.path[first_flags(I)].str.extract(r'level2_(\w+)D5_spx')[0]); [offsets(d) for d in (3,4,6)]; [lam(d,np.array([5.]),np.array([5.])) for d in (3,4,5,6)]
    with mp.Pool(4) as p: T=pd.concat(p.map(job,S.to_dict('records'),chunksize=1))
    T['exposure']=T.path.str.extract(r'level2_(\w+D\d)_spx')[0]; T['first']=T.exposure.str[:-2].isin(first).astype(int); T=T.sort_values(['name','det','mjd'])
    T['mjd']=T.mjd.round(5); T['lam']=T.lam.round(4)
    for c in ['f','e']+[f'k{i+1}' for i in range(8)]: T[c]=T[c].round(1)
    T['c']=T.c.round(3); T['x']=T.x.round(1); T['y']=T.y.round(1)
    T[['name','det','exposure','mjd','lam','first','x','y','f','e','c']+[f'k{i+1}' for i in range(8)]].to_csv(sys.argv[2],index=False); print(len(T))
