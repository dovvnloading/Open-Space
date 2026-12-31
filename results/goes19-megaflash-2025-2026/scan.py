"""python scan.py SAT YYYYDDD OUTDIR  - one UTC day; writes components >=100 km or >=5 s"""
import sys,time,json,datetime as dt,numpy as np,concurrent.futures as cf,os
from glmlib import *; from fastcl import labels
MINKM=100.; MINS=5.
def comps(m,lab,t0):
    """summaries of components with fast bbox pre-cut"""
    gl=np.where(m['gf']>=0,lab[np.where(m['gf']>=0,m['gf'],0)],-1); ok=np.where(gl>=0)[0]
    o=ok[np.argsort(gl[ok],kind='stable')]; u,st=np.unique(gl[o],return_index=True); en=np.r_[st[1:],len(o)]
    if not len(o): return []
    la,lo,t=m['glat'][o],m['glon'][o],m['gt'][o]
    r=lambda v:np.maximum.reduceat(v,st)-np.minimum.reduceat(v,st)
    dla=r(la);dlo=r(lo);dur=r(t); diag=111.2*np.hypot(dla,dlo)
    out=[]
    for i in np.where((diag>=MINKM)|(dur>=MINS))[0]:
        q=o[st[i]:en[i]]; e,p1,p2=extent(m['glat'][q],m['glon'][q])
        if e<MINKM and dur[i]<MINS: continue
        out.append(dict(km=round(float(e),2),dur=round(float(dur[i]),3),t0=round(float(m['gt'][q].min()),3),p1=[round(float(x),3) for x in p1],p2=[round(float(x),3) for x in p2],ng=int(en[i]-st[i]),lab=int(u[i]),q=q))
    return out
def hour(sat,t0,keys,ex):
    def one(k):
        try: return get(sat,k)
        except Exception as e: return None
    bs=list(ex.map(one,keys)); bad=[k for k,b in zip(keys,bs) if b is None]; ds=[]
    for k,b in zip(keys,bs):
        if b is None: ds.append(None); continue
        try: ds.append(parse(b,t0))
        except Exception as e: ds.append(None); bad.append(k)
    m=merge(ds); m['nwrap']=sum(d['nwrap'] for d in ds if d); return m,bad,sum(len(b) for b in bs if b)
def day(sat,d,out):
    T=dt.datetime.strptime(d,'%Y%j'); fn=f'{out}/G{sat}_{d}.json'
    if os.path.exists(fn): return
    a=time.time(); pre=lst(sat,f'GLM-L2-LCFA/{T-dt.timedelta(hours=1):%Y/%j/%H}/')[-3:]; ks=lst(sat,f'GLM-L2-LCFA/{T:%Y/%j}/'); post=lst(sat,f'GLM-L2-LCFA/{T+dt.timedelta(days=1):%Y/%j}/00/')[:3]
    allk=pre+ks+post; stt=np.array([(start(k)-T).total_seconds() for k in allk]); rows=[];hrs=[];keep={}
    with cf.ThreadPoolExecutor(10) as ex:
        for h in range(24):
            sel=[k for k,s in zip(allk,stt) if h*3600-60<=s<h*3600+3660]
            n0=sum(1 for s in stt if h*3600<=s<h*3600+3600)
            if not sel: hrs.append([h,0,0,0,0,0,0,0,0]); continue
            t0=T+dt.timedelta(hours=h); m,bad,nb=hour(sat,t0,sel,ex)
            if len(m['fqf'])==0: hrs.append([h,n0,len(bad),nb,0,0,0,0,0]); continue
            ls,ll=labels(m)
            inh=(m['ft0']>=0)&(m['ft0']<3600)
            hrs.append([h,n0,len(bad),nb,int(inh.sum()),int((m['fqf'][inh]>=3).sum()),int(((m['gt']>=0)&(m['gt']<3600)).sum()),int(((m['et']>=0)&(m['et']<3600)).sum()),m['nwrap']])
            L=comps(m,ll,t0)
            for c in comps(m,ls,t0):
                if not(0<=c['t0']<3600): continue
                q=c.pop('q'); fl=np.unique(m['gf'][q]); lb=c.pop('lab'); lk=[x for x in L if x['lab']==int(ll[fl[0]])]
                c['nf']=int(len(fl)); c['nterm']=int((m['fqf'][fl]>=3).sum()); c['loose_km']=lk[0]['km'] if lk else None; c['loose_dur']=lk[0]['dur'] if lk else None
                c['h']=h; c['gqbad']=int((m['gqf'][q]!=0).sum())
                if c['dur']<=30 and (c['km']>=350 or (c['dur']>=12 and c['km']>=100)):  # points kept for the cloud screen; solar storms run far longer
                    key=f'{h:02d}_{c["t0"]:.3f}'; keep[key]=np.c_[m['gt'][q],m['glat'][q],m['glon'][q],m['gen'][q],m['gar'][q],m['gf'][q]]
                rows.append(c)
    if keep: np.savez_compressed(f'{out}/G{sat}_{d}.npz',**keep)
    json.dump(dict(sat=sat,day=d,secs=time.time()-a,hours=hrs,comps=rows),open(fn+'.tmp','w')); os.replace(fn+'.tmp',fn)
    b=max([c['km'] for c in rows] or [0]); print(d,'n',len(rows),'max %.0f km'%b,'maxdur %.1f'%max([c['dur'] for c in rows] or [0]),'%.0fs'%(time.time()-a),flush=True)
if __name__=='__main__':
    os.makedirs(sys.argv[3],exist_ok=True)
    for d in sys.argv[2].split(','):
        try: day(int(sys.argv[1]),d,sys.argv[3])
        except Exception as e: print('FAIL',d,repr(e),flush=True)
