"""Merge shard outputs.  python collect.py INDIR OUTFILE"""
import sys,glob,gzip,json
rows=[json.loads(l) for f in sorted(glob.glob(sys.argv[1]+'/shard-*.jsonl.gz')) for l in gzip.open(f,'rt')]
rows.sort(key=lambda r:r['ID'])
with open(sys.argv[2],'wb') as o, gzip.GzipFile(fileobj=o,mode='wb',mtime=0,filename='') as g:
  for r in rows: g.write((json.dumps(r,separators=(',',':'))+'\n').encode())
print(len(rows),{s:sum(r['status'][:8]==s for r in rows) for s in {r['status'][:8] for r in rows}})
