import gzip,json,numpy as np,collections
C='/home/claude/open-space/results/temperate-red-dwarf-planets-2026/'
a=[];b=[]; n=0
for l in gzip.open(C+'search.jsonl.gz','rt'):
  r=json.loads(l)
  if r.get('status')!='searched': continue
  n+=1; ns=len(r['sectors'])
  for k,o in(('peaks',a),('inverted',b)):
    p=[x for x in r.get(k,[]) if x['it']==0]
    if p: o.append((p[0]['stat'],p[0]['P'],p[0]['chi2'],ns,p[0]['D']))
a=np.array(a);b=np.array(b); print(n)
for s in (6,6.5,7,7.5,8,8.5,9,10,12): print(s,'real',(a[:,0]>=s).sum(),'inv',(b[:,0]>=s).sum(),'inv chi2<1.6',((b[:,0]>=s)&(b[:,2]<1.6)).sum(),'real chi2<1.6',((a[:,0]>=s)&(a[:,2]<1.6)).sum())
