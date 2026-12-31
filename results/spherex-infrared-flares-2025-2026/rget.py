import io,struct,requests,threading,pyarrow.parquet as pq,pyarrow as pa,time
B='https://stpubdata.s3.amazonaws.com/'
_l=threading.local()
def S():
    if not hasattr(_l,'s'): _l.s=requests.Session()
    return _l.s
def rng(k,a,b):
    for i in range(6):
        try:
            r=S().get(B+k,headers={'Range':f'bytes={a}-{b-1}'},timeout=60)
            if r.status_code in(200,206) and len(r.content)==b-a: return r.content
        except Exception as e: err=e
        time.sleep(1.5*2**i)
    raise IOError(f'{k} {a}-{b}')
class F(io.RawIOBase):
    def __init__(s,size): s.size=size;s.seg=[];s.p=0
    def add(s,a,d): s.seg.append((a,d))
    def readable(s):return True
    def seekable(s):return True
    def tell(s):return s.p
    def seek(s,o,w=0): s.p=o if w==0 else (s.p+o if w==1 else s.size+o); return s.p
    def read(s,n=-1):
        if n<0:n=s.size-s.p
        for a,d in s.seg:
            if a<=s.p and s.p+n<=a+len(d):
                r=d[s.p-a:s.p-a+n]; s.p+=n; return r
        raise IOError(('miss',s.p,n))
def footer(k,size,tail=90000):
    a=max(0,size-tail); d=rng(k,a,size); n=struct.unpack('<I',d[-8:-4])[0]+8
    if n>len(d): a=size-n; d=rng(k,a,size)
    f=F(size); f.add(a,d); return f
def read(k,size,cols,gap=60000):
    f=footer(k,size); m=pq.ParquetFile(f).metadata
    R=[]
    for g in range(m.num_row_groups):
        rg=m.row_group(g)
        for i in range(rg.num_columns):
            c=rg.column(i)
            if c.path_in_schema in cols:
                o=c.data_page_offset
                if c.dictionary_page_offset is not None: o=min(o,c.dictionary_page_offset)
                R.append((o,o+c.total_compressed_size))
    R.sort(); M=[]
    for a,b in R:
        if M and a-M[-1][1]<gap: M[-1][1]=max(b,M[-1][1])
        else: M.append([a,b])
    for a,b in M: f.add(a,rng(k,a,b))
    f.seek(0); pf=pq.ParquetFile(f); t=pf.read(columns=cols,use_threads=False)
    return t,m.metadata
