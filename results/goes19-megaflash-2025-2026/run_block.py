"""python run_block.py SAT FIRST_YYYYDDD LAST_YYYYDDD BLOCK NBLOCKS OUTDIR: scan every NBLOCKS-th day with 4 processes"""
import sys,datetime as dt,subprocess,os,concurrent.futures as cf
here=os.path.dirname(os.path.abspath(__file__)); sat,a,b,k,n,out=sys.argv[1:]; k=int(k);n=int(n)
p=lambda s:dt.datetime.strptime(s,'%Y%j'); days=[(p(a)+dt.timedelta(days=i)).strftime('%Y%j') for i in range((p(b)-p(a)).days+1)][k::n]
os.makedirs(out,exist_ok=True)
def one(d):
    for t in range(2):
        r=subprocess.run([sys.executable,os.path.join(here,'scan.py'),sat,d,out],capture_output=True,text=True); print(r.stdout.strip(),r.stderr.strip()[-300:],flush=True)
        if os.path.exists(f'{out}/G{sat}_{d}.json'): return d
    return None
with cf.ThreadPoolExecutor(4) as ex: r=list(ex.map(one,days))
print('done',sum(x is not None for x in r),'of',len(days),'failed',[d for d,x in zip(days,r) if x is None])
