import pysam,re,sys,os,pickle,threading,time
from concurrent.futures import ProcessPoolExecutor
U0='https://gnomad-public-us-east-1.s3.amazonaws.com/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.%s.vcf.bgz'
D={}
def go(chunk):
    out=[];bad=[]
    for i,ch,s,e in chunk:
        # only +-30 nt around both edges is needed; for exon <=200 fetch as one window
        for k in range(5):
            try:
                if ch not in D:D[ch]=pysam.TabixFile(U0%ch,index=f'/tmp/dt/tbi/{ch}.tbi')
                r=[]
                for l in D[ch].fetch(ch,s-31,e+30):
                    q=l.split('\t',8)
                    if len(q[3])==1 and len(q[4])==1:
                        x=re.match(r'AC=(\d+);AN=(\d+)',q[7]);r.append((i,int(q[1]),q[3],q[4],q[6],int(x[1]),int(x[2])))
                out+=r;break
            except Exception as ex:D.clear();time.sleep(1+k);err=repr(ex)[:100]
        else:bad.append((i,err))
    return out,bad
if __name__=='__main__':
    T,o=pickle.load(open(sys.argv[1],'rb')),sys.argv[2];T.sort(key=lambda x:(x[1],x[2]))
    ch=[T[i:i+40] for i in range(0,len(T),40)];t=time.time();O=[];B=[]
    with ProcessPoolExecutor(24) as P:
        for n,(a,b) in enumerate(P.map(go,ch)):
            O+=a;B+=b
            if n%50==0:print(n,len(ch),round(time.time()-t),len(B),flush=True)
    pickle.dump((O,B),open(o,'wb'));print('DONE',len(O),len(B),round(time.time()-t),flush=True)
