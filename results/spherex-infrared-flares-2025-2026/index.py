"""List every SPHEREx detector-N Level-2 exposure in DR1 and QR3 and read its pointing from the first 26 kB.
usage: index.py DETECTOR OUT.csv"""
import sys,re,csv,time,urllib.parse,requests,multiprocessing as mp,concurrent.futures as cf
B='https://nasa-irsa-spherex.s3.amazonaws.com/'; det=sys.argv[1]; S=requests.Session()
KEYS=['MJD-AVG','CRVAL1','CRVAL2','PC1_1','PC1_2','PC2_1','PC2_2']
def ls(p,delim=''):
    tok=''
    while 1:
        q={'list-type':'2','prefix':p}
        if delim: q['delimiter']=delim
        if tok: q['continuation-token']=tok
        for a in range(6):
            r=S.get(B,params=q,timeout=60)
            if r.ok: break
            time.sleep(2**a)
        t=r.text; yield from re.findall(r'<Contents><Key>([^<]*)</Key>',t); yield from re.findall(r'<CommonPrefixes><Prefix>([^<]*)',t)
        m=re.search(r'<NextContinuationToken>([^<]*)',t)
        if not m: return
        tok=m[1].replace('&amp;','&')
def files(w): return [k for s in ls(w,'/') if s!=w and s.endswith('/') for k in ls(s+det+'/') if k.endswith('.fits')]
def head(k):
    d=''
    for t in range(6):
        try:
            r=S.get(B+k,headers={'Range':'bytes=0-25919'},timeout=30)
            if r.status_code==206: d=r.content.decode('latin1'); break
        except Exception: pass
        time.sleep(1.5**t)
    v=[]
    for q in KEYS:
        i=d.find('%-8s='%q); v.append(d[i+10:i+31].split('/')[0].strip() if i>0 else '')
    return [k]+v
def heads(c):
    with cf.ThreadPoolExecutor(20) as ex: return list(ex.map(head,c))
if __name__=='__main__':
    W=[w for rel in ('dr1','qr3') for w in ls(rel+'/level2/','/') if w.count('/')==3]
    with cf.ThreadPoolExecutor(24) as ex: R=sorted(k for x in ex.map(files,W) for k in x)
    O=[]
    with mp.Pool(8) as p:
        for o in p.imap_unordered(heads,[R[i:i+400] for i in range(0,len(R),400)]): O+=o
    bad=[o[0] for o in O if '' in o]; O=sorted([o for o in O if '' not in o],key=lambda o:(float(o[1]),o[0]))
    w=csv.writer(open(sys.argv[2],'w')); w.writerow(['path','mjd','ra','dec','pc11','pc12','pc21','pc22']); w.writerows(O); print(len(R),'files',len(O),'indexed',len(bad),'unreadable',bad[:5])
