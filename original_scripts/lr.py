import csv,json,os,sys,subprocess,urllib.request,pandas as pd,time
from concurrent.futures import ThreadPoolExecutor
W='/tmp/cs/lr';os.makedirs(W,exist_ok=True)
A,MX2,*_=pd.read_pickle('/tmp/cs/roles.pkl')
open(W+'/t.bed','w').write(''.join(f'{c}\t{a-1}\t{b}\n' for c,a,b in sorted({(m.ch,min(m.x0,m.y0),max(m.x1,m.y1)) for m in MX2.itertuples()})))
L=[r for r in csv.DictReader(open('PROJECT/long-read/tables/long_read_libraries.csv')) if r['type']=='tissue']
def meta(r):
    for k in range(4):
        try:
            j=json.load(urllib.request.urlopen(urllib.request.Request(f"https://www.encodeproject.org/files/{r['file']}/?format=json",headers={'Accept':'application/json'}),timeout=60));return r['file'],r['sample_group'],j['file_size'],j['s3_uri'].replace('s3://encode-public/','https://encode-public.s3.amazonaws.com/')
        except Exception as e:time.sleep(2)
    print('meta fail',r['file'])
with ThreadPoolExecutor(8) as P:M=[x for x in P.map(meta,L) if x]
json.dump(M,open(W+'/files.json','w'));print(len(M),round(sum(x[2] for x in M)/1e9,1),'GB',flush=True)
prog="import pysam,sys;pysam.view('-b','-F','2308','-L',sys.argv[1],'-o',sys.argv[2],'-',catch_stdout=False)"
def go(x):
    a,s,n0,u=x;o=f'{W}/{a}.bam'
    if os.path.exists(o):return
    for k in range(4):
        t=time.time();p=subprocess.run(['bash','-c',f"set -o pipefail; curl -sSf '{u}' | tee >(wc -c > {W}/{a}.n) | {sys.executable} -c \"{prog}\" {W}/t.bed {o}.tmp"],capture_output=True,text=True);time.sleep(.5)
        if p.returncode==0 and int(open(f'{W}/{a}.n').read() or 0)==n0:os.rename(o+'.tmp',o);print(a,s,round(n0/1e9,2),round(time.time()-t),flush=True);return
        time.sleep(3)
    print('FAILED',a,p.stderr[-200:],flush=True)
with ThreadPoolExecutor(5) as P:list(P.map(go,sorted(M,key=lambda x:x[2])))
print('ALLDONE',flush=True)
