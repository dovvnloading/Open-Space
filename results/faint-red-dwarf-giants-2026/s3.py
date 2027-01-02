"""Anonymous reads of public AWS buckets with pyarrow alone."""
from pyarrow import fs as F
_f={}
def fs(bucket):
  if bucket not in _f: _f[bucket]=F.S3FileSystem(anonymous=True,region=F.resolve_s3_region(bucket))
  return _f[bucket]
def text(p): return fs(p.split('/')[0]).open_input_stream(p).read().decode()
def files(base):
  """base.parquet, or every parquet file in the folder base/"""
  q=fs(base.split('/')[0]); i=q.get_file_info(base+'.parquet')
  if i.type==F.FileType.File: return [i.path]
  return [x.path for x in q.get_file_info(F.FileSelector(base,allow_not_found=True)) if x.path.endswith('.parquet')]
def opened(p): return fs(p.split('/')[0]).open_input_file(p)
