# Minimal remote bigWig reader (range requests) for the exon intervals
import sys,json,csv,struct,zlib,math,requests
from concurrent.futures import ThreadPoolExecutor
u,out=sys.argv[1:3];S=requests.Session();S.mount('https://',requests.adapters.HTTPAdapter(pool_maxsize=16,max_retries=4));C={}
def rd(o,n):
    if n>65536:
        r=S.get(u,headers={'Range':f'bytes={o}-{o+n-1}'},timeout=60);assert r.status_code==206;return r.content
    r=b''
    while len(r)<n:
        k=(o+len(r))>>16
        if k not in C:
            q=S.get(u,headers={'Range':f'bytes={k<<16}-{((k+1)<<16)-1}'},timeout=60);assert q.status_code==206,q.status_code;C[k]=q.content
        d=C[k][(o+len(r))&65535:][:n-len(r)];assert d;r+=d
    return r
h=struct.unpack('<IHHQQQHHQQIQ',rd(0,64));assert h[0]==0x888FFC26;ct,ix=h[3],h[5]
_,_,ks,vs,_,_=struct.unpack('<IIIIQQ',rd(ct,32));ch={}
def tree(o):
    leaf,_,n=struct.unpack('<BBH',rd(o,4));o+=4
    for i in range(n):
        x=rd(o+i*(ks+8),ks+8)
        if leaf:ch[x[:ks].rstrip(b'\0').decode()]=struct.unpack('<I',x[ks:ks+4])[0]
        else:tree(struct.unpack('<Q',x[ks:])[0])
tree(ct+32)
def blocks(o,c,s,e):
    leaf,_,n=struct.unpack('<BBH',rd(o,4));z=32 if leaf else 24;x=rd(o+4,n*z);r=[]
    for i in range(n):
        q=struct.unpack('<IIIIQQ' if leaf else '<IIIIQ',x[i*z:(i+1)*z])
        if (q[0],q[1])<(c,e) and (q[2],q[3])>(c,s):r+=[(q[4],q[5])] if leaf else blocks(q[4],c,s,e)
    return r
def get(x):
    c,p=x.split(':');s,e=map(int,p.split('-'));s-=1;c=ch[c];v=[None]*(e-s)
    for o,n in blocks(ix+48,c,s,e):
        d=rd(o,n);d=zlib.decompress(d) if h[10] else d
        cc,bs,be,step,span,ty,_,cnt=struct.unpack('<IIIIIBBH',d[:24])
        for i in range(cnt):
            if ty==1:a,b,w=struct.unpack_from('<IIf',d,24+12*i)
            elif ty==2:a,w=struct.unpack_from('<If',d,24+8*i);b=a+span
            else:w,=struct.unpack_from('<f',d,24+4*i);a=bs+i*step;b=a+span
            for k in range(max(a,s),min(b,e)):v[k-s]=round(w,4)
    return x,v
ex=set()
for r in csv.DictReader(open('PROJECT/case-search/tables/paired_coding_variants.csv')):ex|={r['A'],r['B']}
with ThreadPoolExecutor(8) as P:o=dict(P.map(get,sorted(ex)))
json.dump(o,open(out,'w'));print(out,len(o),'missing',sum(z is None for v in o.values() for z in v),'of',sum(map(len,o.values())))
