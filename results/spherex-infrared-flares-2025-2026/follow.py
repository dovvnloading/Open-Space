"""Rule 5b and confirmation: forced, wavelength-matched differences in detectors 5, 4 and 6 for every selected source.
usage: follow.py SELECTED.csv OUT.csv (needs index.csv from index.py)"""
import sys,types,numpy as np,pandas as pd,multiprocessing as mp,warnings; warnings.filterwarnings('ignore')
from forced import *
import forced as FF
def job(r):
    try:
        o=dict(tile=r.tile,o=r.o); hi=(r.t0_hi,r.t1_hi); lo=(r.t0_lo,r.t1_lo)
        for d in (5,4,6):
            T=forced(r.ra_hi,r.dec_hi,d,workers=12)
            if not len(T): o.update({f'd{d}_n_hi':0}); continue
            # other detectors see the position some days earlier or later: widen windows to the pass
            m=matched(T,(hi[0]-35,hi[1]+35),(lo[0]-35,lo[1]+35)); s=m['df']/m['edf'] if m['df']==m['df'] else np.nan
            o.update({f'd{d}_{k}':m[k] for k in ('n_hi','n_lo','df','edf','ratio')}); o[f'd{d}_sig']=s
            if d==5 and not (s>=5 and m['ratio']>=1.4): break
        return o
    except Exception as e: return dict(tile=r.tile,o=r.o,err=repr(e)[:100])
if __name__=='__main__':
    S=pd.read_csv(sys.argv[1]); FF.index(); [offsets(d) for d in (4,6)]; [lam(d,np.array([5.]),np.array([5.])) for d in (4,5,6)]
    with mp.Pool(10) as p: O=list(p.imap_unordered(job,[types.SimpleNamespace(**d) for d in S.to_dict('records')],chunksize=2))
    F=S.merge(pd.DataFrame(O),on=['tile','o']); F.to_csv(sys.argv[2],index=False,float_format='%.7g')
    ok=(F.d5_sig>=5)&(F.d5_ratio>=1.4); print('forced D5 pass',ok.sum(),'of',len(F))
