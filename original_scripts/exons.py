import gzip,pickle,pandas as pd,time,sys
t0=time.time()
def parse(f,mane):
    tx={}
    for l in gzip.open(f,'rt'):
        if l[0]=='#':continue
        c=l.rstrip('\n').split('\t')
        if c[2] not in('exon','CDS'):continue
        a=c[8]
        if mane and 'MANE_Select' not in a:continue
        if not mane and 'transcript_type "protein_coding"' not in a:continue
        i=a.find('transcript_id "')+15;t=a[i:a.index('"',i)];r=tx.get(t)
        if r is None:
            i=a.find('gene_name "')+11;j=a.find('gene_id "')+9
            r=tx[t]=dict(g=a[i:a.index('"',i)],id=a[j:a.index('"',j)].split('.')[0],ch=c[0],st=c[6],ex=[],cds=[],pcl='Plus_Clinical' in a)
        r['ex' if c[2]=='exon' else 'cds'].append((int(c[3]),int(c[4])))
    return tx
M=parse('/tmp/gt/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz',True);G=parse('/tmp/gt/gencode.gtf.gz',False)
G={t:r for t,r in G.items() if r['cds']}
mg={r['id']:(t,r) for t,r in M.items()}
rows={}
for t,r in M.items():
    ex=sorted(r['ex']);cds=set(r['cds'])
    for k in range(1,len(ex)-1):
        if ex[k] in cds:rows[(r['ch'],*ex[k],r['st'])]=(r['g'],r['id'],'MANE',t,k+1 if r['st']=='+' else len(ex)-k,len(ex))
for t,r in G.items():
    if r['id'] not in mg:continue
    me=mg[r['id']][1]['ex'];ex=sorted(r['ex']);cds=sorted(r['cds'])
    ms,me_=min(x[0] for x in me),max(x[1] for x in me)
    for k in range(1,len(ex)-1):
        s,e=ex[k];key=(r['ch'],s,e,r['st'])
        if key in rows or not(ms<s and e<me_):continue
        if any(a<=e and b>=s for a,b in me):continue
        if not any(a==s and b==e for a,b in cds):continue
        rows[key]=(r['g'],r['id'],'out',t,None,len(ex))
A=pd.DataFrame([(*k,*v) for k,v in rows.items()],columns='ch s e st g gid kind tx exno nex'.split());A['L']=A.e-A.s+1
A=A[A.ch.str.match(r'chr[\dX]+$')].reset_index(drop=True)
print(A.kind.value_counts().to_dict(),time.time()-t0)
ek={x:i for i,x in enumerate(zip(A.ch,A.s,A.e,A.st))};cx=[set() for _ in range(len(A))]
for src in(G,M):
    for t,r in src.items():
        ex=sorted(r['ex'])
        for i in range(1,len(ex)-1):
            j=ek.get((r['ch'],*ex[i],r['st']))
            if j is not None:cx[j].add((ex[i-1][1],ex[i+1][0]))
mj={}
for t,r in M.items():
    ex=sorted(r['ex']);mj[r['id']]=[(ex[i][1],ex[i+1][0]) for i in range(len(ex)-1)]
need=set();jx=[]
for ch,s,e,st,c,kd,gid in zip(A.ch,A.s,A.e,A.st,cx,A.kind,A.gid):
    up={f'{ch}:{a+1}-{s-1}:{st}' for a,b in c};dn={f'{ch}:{e+1}-{b-1}:{st}' for a,b in c}
    sk={f'{ch}:{a+1}-{b-1}:{st}' for a in{x[0] for x in c} for b in{x[1] for x in c}}
    if kd=='out':sk|={f'{ch}:{a+1}-{b-1}:{st}' for a,b in mj[gid] if a<s and b>e}
    jx.append((up,dn,sk));need|=up|dn|sk
open('/tmp/gt/need.txt','w').write('\n'.join(need)+'\n');pickle.dump((A,jx),open('/tmp/gt/jx.pkl','wb'));print(len(need),time.time()-t0)
pickle.dump({r['id']:(r['g'],t,r['ch'],r['st'],sorted(r['ex'])) for t,r in M.items()},open('/tmp/gt/mane.pkl','wb'))
