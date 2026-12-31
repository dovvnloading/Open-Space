"""Apply frozen rules 1-5 and 1b of PROTOCOL.md. usage: select_changes.py candidates.csv.gz OUT.csv lightcurves.csv.gz"""
import sys,numpy as np,pandas as pd
def steady(S,L):
    """rule 1b: span and positional scatter of the brighter-pass detections (L = lightcurves table)"""
    K=L.merge(S[['tile','o','t0_hi','t1_hi']],on=['tile','o']); K=K[(K.t>=K.t0_hi-.01)&(K.t<=K.t1_hi+.01)]; g=K.groupby(['tile','o'])
    r=pd.DataFrame(dict(span=g.t.max()-g.t.min(),rra=g.ra.std()*3600,rdec=g.dec.std()*3600,md=g.dec.mean())); r['rra']*=np.cos(np.radians(r.md)); S=S.merge(r.drop(columns='md').reset_index(),on=['tile','o'],how='left')
    return S[(S.span>=2)&(S.rra<=1.3)&(S.rdec<=1.3)]
def select(C,inj=False):
    C=(C if 'inj' not in C else C[(C.inj>=0) if inj else (C.inj<0)]).copy(); A,L=C.kind.eq('A'),C.kind.eq('L')
    df=np.where(A,C.f_hi-C.f_lo,C.f_hi)
    r1=(C.n_hi>=8)&(C.n_hi>=.5*C.cov_hi)&(C.c_hi<=.8)
    r23=(A&(C.ratio>=1.4)&(df>=500)&(C.sig>=6))|(L&(C.f_hi>=1000)&(C.f_hi/C.err_hi>=8)&(C.cov_lo>=6)&(C.n_lo<=.25*C.cov_lo))
    r4=(C.nb15<=.5*df)&(C.nb60<=5e4)&(C.nb180<=1e6); r5=(C.aw_d<=2.5)|(C.aw_d>10)
    C['df']=df; C['rises']=C.t0_hi>C.t0_lo; n=dict(measured=int((A|L).sum()),rule1=int(((A|L)&r1).sum()),rule23=int((r1&r23).sum()),rule4=int((r1&r23&r4).sum()),rule5=int((r1&r23&r4&r5).sum()))
    S=C[r1&r23&r4&r5].sort_values('df',ascending=False).drop_duplicates(['tile','o']); return S,n
if __name__=='__main__':
    C=pd.read_csv(sys.argv[1],dtype={'aw_cc_flags':str,'aw_source_id':str}); S,n=select(C); L=pd.read_csv(sys.argv[3]); S=steady(S,L); n['rule1b']=len(S); S.to_csv(sys.argv[2],index=False,float_format='%.7g'); print(n,len(S),S.rises.sum(),'rising')
