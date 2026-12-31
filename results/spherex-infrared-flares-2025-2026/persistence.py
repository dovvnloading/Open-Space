"""Rule 5c: persistence ghosts. SPHEREx steps by a fixed small offset between consecutive exposures. A bright star leaves a
residual on its old pixels, which then falls at one fixed sky offset in every later exposure of the sequence, but never in the
first exposure after a large slew. A real source is there in the first exposure too.
usage: persistence.py SELECTED.csv lightcurves.csv.gz index.csv OUT.csv"""
import sys,numpy as np,pandas as pd
def first_flags(I):
    r,d=np.radians(I.ra.values),np.radians(I.dec.values); v=np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
    sep=np.degrees(np.arccos(np.clip((v[1:]*v[:-1]).sum(1),-1,1))); return np.r_[True,(sep>1.)|(np.diff(I.mjd.values)*86400>400)]
def pix(ra,dec,J):
    r,d,d0=np.radians(ra-J.ra.values),np.radians(dec),np.radians(J.dec.values); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(r); c=np.where(c<=0,np.nan,c)
    xi,et=np.degrees(np.cos(d)*np.sin(r)/c),np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(r))/c); D=J.pc11*J.pc22-J.pc12*J.pc21
    return ((J.pc22*xi-J.pc12*et)/D).values,((-J.pc21*xi+J.pc11*et)/D).values
def counts(S,L,I):
    I=I.sort_values('mjd').reset_index(drop=True); I['first']=first_flags(I); t=I.mjd.values; O=[]
    G={k:g for k,g in L[L.set_index(['tile','o']).index.isin(S.set_index(['tile','o']).index)].groupby(['tile','o'])}
    for r in S.itertuples():
        a,b=np.searchsorted(t,[r.t0_hi-.02,r.t1_hi+.02]); J=I.iloc[a:b]; J=J[abs(J.dec-r.dec_hi)<4]; x,y=pix(r.ra_hi,r.dec_hi,J); c=(abs(x)<1000)&(abs(y)<1000); J=J[c]
        # light-curve times are stored to about 0.01 d: enough to tell sequences (more than 0.05 d apart), not exposures
        l=G[(r.tile,r.o)].t.values if (r.tile,r.o) in G else np.array([]); m=J.mjd.values; g=np.r_[0,np.cumsum(np.diff(m)>.03)] if len(m) else np.array([],int); f=J['first'].values; full=n=0
        for q in np.unique(g):
            w=g==q
            if f[w].any() and w.sum()>=2: k=int(((l>m[w][0]-.012)&(l<m[w][-1]+.012)).sum()); n+=k>0; full+=k>=w.sum()
        O.append((n,full))
    S=S.copy(); S[['sequences','complete']]=np.array(O).reshape(-1,2)
    S['persist']=np.where(S.sequences<2,'untested',np.where(S.complete<.4*S.sequences,'ghost','ok')); return S
if __name__=='__main__':
    S=counts(pd.read_csv(sys.argv[1]),pd.read_csv(sys.argv[2]),pd.read_csv(sys.argv[3])); S.to_csv(sys.argv[4],index=False,float_format='%.7g'); print(S.groupby(['kind','persist']).size().to_dict())
