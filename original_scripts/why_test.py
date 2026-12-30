# Cells of Rule 6 and Rule 7 (Table S6), copied from the run record.
# They need variables (A, MX2, T, CV, PX and others) left in memory by earlier code such as paired_test.py, and do not run alone.

seen=set();keep=[]
for r in M5.itertuples():
    keep.append(r.A not in seen and r.B not in seen);seen|={r.A,r.B}
U5=M5[keep];jt(U5,['brain'],'mis');jt(U5,['brain'],'syn')
nc=~M5.g.str.match(r'^(SCN|CACNA|GRI|GLRA)');jt(M5[nc],['brain'],'mis')
jt(M5,['brain','pbrain'],'mis');jt(M5,['brain'],'lof');jt(M5,['brain'],'lof') if 0 else None
z=[]
import io,contextlib
for g in M5.g.unique():
    b=io.StringIO()
    with contextlib.redirect_stdout(b):jt(M5[M5.g!=g],['brain'],'mis',2)
    z.append((float(re.search(r'obs \d+ ([\d.]+)',b.getvalue())[1]),g))
print('leave-one-out',min(z),max(z))
code='\n'.join(["# Rules 4 and 5 in Table S6. Needs intermediate files made by the other scripts in this folder.","import pandas as pd,numpy as np","from scipy.special import expit","M5=pd.read_csv('../tables/paired_coding_variants.csv')"])+'''
def jt(d,cs,c,B=2000,seed=1):
    """Paired test: observed variants of twin A given both twins; offset log(expected A/B); covariate use(A)-use(B). Gene bootstrap."""
    d=d.dropna(subset=cs);d=d[d[c+'ox']+d[c+'oy']>0].reset_index(drop=True);X=2*d[cs].values-1;off=np.log(d[c+'ex']/d[c+'ey']).values
    ox,oy=d[c+'ox'].values.astype(float),d[c+'oy'].values.astype(float)
    def f(w):
        b=np.zeros(len(cs))
        for _ in range(30):
            q=expit(off+X@b);W=w*(ox+oy)*q*(1-q);st=np.linalg.solve(X.T@(W[:,None]*X)+1e-9*np.eye(len(cs)),X.T@(w*(ox-(ox+oy)*q)));b+=np.clip(st,-2,2)
            if abs(st).max()<1e-8:break
        return b
    gi=pd.factorize(d.g)[0];n=gi.max()+1;rg=np.random.default_rng(seed)
    bs=[f(np.bincount(rg.integers(0,n,n),minlength=n)[gi].astype(float)) for _ in range(B)]
    lo,hi=np.exp(np.percentile(bs,[2.5,97.5],axis=0));print(c,cs,len(d),int((ox+oy).sum()),np.exp(f(np.ones(len(d)))).round(2),lo.round(2),hi.round(2))
for c in('mis','syn'):
    for t in(['brain'],['med'],['heart'],['muscle'],['brain','heart'],['brain','muscle'],['brain','heart','muscle']):jt(M5,t,c)
'''
open('PROJECT/case-search/code/paired_test.py','w').write(code)
print(subprocess.run('cd PROJECT/case-search/code && timeout 60 python paired_test.py',shell=True,capture_output=True,text=True))

# ---- next cell ----
am=pd.concat([pd.read_csv('/tmp/cs/am_hg38.tsv',sep='\t',header=None)[[0,1,3,8]].set_axis(['c','p','a','am'],axis=1),pd.read_csv('/tmp/cs/am_isoforms_hg38.tsv',sep='\t',header=None)[[0,1,3,7]].set_axis(['c','p','a','am'],axis=1)]).groupby(['c','p','a']).am.mean().to_dict()
nw_src=open('/tmp/cs/homolog.py').read().split('import difflib')[1].split("by={c:d")[0];exec(nw_src,ns);nw=ns['nw'];prot=ns['prot']
same={};idn={}
for m in MX2.itertuples():
    try:(pa,oa),(pb,ob)=prot(m.i),prot(m.j)
    except Exception:continue
    mp=nw(pa,pb);I2=sum(pa[x]==pb[y] for x,y in mp.items())/max(len(pa),len(pb))
    for x in range(len(pa)):same[(m.i,m.j,m.i,x)]=(x in mp and pa[x]==pb[mp[x]])
    inv={y:x for x,y in mp.items()}
    for y in range(len(pb)):same[(m.i,m.j,m.j,y)]=(y in inv and pa[inv[y]]==pb[y])
    idn[(m.i,m.j)]=I2
rw=[]
for i in S:
    a=A.loc[i]
    if a.ch in('chrX','chrY') or an.get(i,0)<1e6 or not ph[i]:continue
    s=XS[i];fw=s if a.st=='+' else rc(s);n=int(a.L);o=(3-ph[i].most_common(1)[0][0])%3;ex=fw[3:3+n]
    for k in range(1,n-3):
        j=(k-o)//3;c0=o+3*j
        if j<0 or c0+3>n:continue
        cd=ex[c0:c0+3];w=(k-o)%3;ctx=fw[3+k-1:3+k+2];pos=a.s+k if a.st=='+' else a.e-k
        for b in 'ACGT':
            if b==ex[k]:continue
            a2=cod[cd[:w]+b+cd[w+1:]];cls='syn' if a2==cod[cd] else 'lof' if a2=='*' else 'mis'
            rv=ctx[1] in 'AG';mt=(rc(ctx) if rv else ctx)+'>'+(rc(b) if rv else b);g=b if a.st=='+' else rc(b)
            rw.append((i,cls,j,rate[mt],(i,pos,g) in ok5,am.get((a.ch,pos,g),np.nan)))
Y2=pd.DataFrame(rw,columns='i cls j e obs am'.split());mis=Y2[Y2.cls=='mis'];print('AM coverage',mis.am.notna().mean(),mis.groupby('i').am.apply(lambda z:z.notna().mean()).lt(.5).sum(),'exons <50%')
GT=pd.read_csv('/tmp/gt/gm.gct.gz',sep='\t',skiprows=2);tc=[c for c in GT.columns if c not in('Name','Description')]
def tg(c):
    c0=c.lower()
    for k,v in (('brain','brain'),('heart','heart'),('muscle','muscle'),('nerve','nerve'),('artery','vessel'),('liver','liver'),('kidney','kidney'),('lung','lung'),('skin','skin'),('blood','blood_immune'),('spleen','blood_immune'),('colon','gut'),('small','gut'),('stomach','gut'),('esoph','gut'),('thyroid','thyroid'),('adrenal','adrenal'),('pituitary','pituitary'),('pancreas','pancreas'),('testis','testis'),('ovary','ovary'),('adipose','adipose'),('breast','breast')):
        if k in c0 and 'cells' not in c0:return v
GE=GT.groupby('Description')[tc].max().T;GE=GE.groupby([tg(c) for c in GE.index]).median().T
rows=[]
for m in MX2.itertuples():
    if (m.i,m.j) not in JN.index or (m.i,m.j) not in idn:continue
    r=dict(g=m.g,i=m.i,j=m.j,id=idn[(m.i,m.j)],loeuf=A.loeuf[m.i],**{t:JN.loc[(m.i,m.j)].get(t,np.nan) for t in TH})
    e=GE.loc[m.g] if m.g in GE.index else None;r['top']=e.idxmax() if e is not None else None
    if r['top'] in JN.columns:r['tops']=JN.loc[(m.i,m.j),r['top']]
    for q,x in(('x',m.i),('y',m.j)):
        z=mis[mis.i==x];sm_=z.j.map(lambda k:same.get((m.i,m.j,x,k),False)).astype(bool)
        for nme,mk in(('mis',z.am.notna()|True),('hi',z.am>=.564),('lo',z.am<.34),('diff',~sm_),('same',sm_)):r[nme+'o'+q],r[nme+'e'+q]=z.obs[mk].sum(),z.e[mk].sum()
    rows.append(r)
P6=pd.DataFrame(rows);P6=P6[(P6.misex>0)&(P6.misey>0)];print(len(P6),P6.top.value_counts().to_dict())
def fitw(d,c,cov,w):
    X=(2*d[cov]-1).values;b=0;n=(d[c+'ox']+d[c+'oy']).values;off=np.log(d[c+'ex']/d[c+'ey']).values;ox=d[c+'ox'].values
    for _ in range(40):
        q=expit(off+X*b);st=(w*X*(ox-n*q)).sum()/max((w*X*X*n*q*(1-q)).sum(),1e-9);b+=np.clip(st,-1,1)
        if abs(st)<1e-8:break
    return b
def comp(dA,cA,dB,cB,lab,cov='brain',B=2000):
    f=lambda d,c:d[(d[c+'ex']>0)&(d[c+'ey']>0)&d[cov].notna()&(d[c+'ox']+d[c+'oy']>0)]
    a,b=f(dA,cA),f(dB,cB);gs=sorted(set(a.g)|set(b.g));ix={g:n for n,g in enumerate(gs)};ga,gb=a.g.map(ix).values,b.g.map(ix).values;rg=np.random.default_rng(1)
    pa,pb=fitw(a,cA,cov,np.ones(len(a))),fitw(b,cB,cov,np.ones(len(b)));bs=[]
    for _ in range(B):
        w=np.bincount(rg.integers(0,len(gs),len(gs)),minlength=len(gs));bs.append((fitw(a,cA,cov,w[ga]),fitw(b,cB,cov,w[gb])))
    bs=np.array(bs);q=lambda v,l:np.exp(np.percentile(v,[l,100-l]))
    print(lab,'| A %d pairs %d obs %.2f (%.2f-%.2f)'%(len(a),a[cA+'ox'].sum()+a[cA+'oy'].sum(),np.exp(pa),*q(bs[:,0],2.5)),'| B %d pairs %d obs %.2f (%.2f-%.2f)'%(len(b),b[cB+'ox'].sum()+b[cB+'oy'].sum(),np.exp(pb),*q(bs[:,1],2.5)),'| ratio %.2f (98.75%% %.2f-%.2f)'%(np.exp(pa-pb),*q(bs[:,0]-bs[:,1],.625)))
comp(P6,'hi',P6,'lo','W1 AM high vs low')
h=P6[P6.id>=.3];comp(h,'diff',h,'same','W2 differing vs same residue')
br=P6[P6.top=='brain'];ot=P6[P6.top!='brain'];comp(br,'mis',ot,'mis','W3 brain-top genes vs other')
comp(P6[P6.loeuf<.6],'mis',P6[P6.loeuf>=.6],'mis','W4 LOEUF<.6 vs >=.6')
q=P6.dropna(subset=['tops','brain']);comp(q,'mis',q,'mis','top-tissue share (A and B same)','tops',500);comp(q,'mis',q,'mis','brain share same pairs','brain',500)
oq=q[q.top!='brain'];comp(oq,'mis',oq,'mis','non-brain genes, own top tissue','tops',500)

# ---- next cell ----
def dcomp(d,c,t1,t2,B=2000):
    d=d.dropna(subset=[t1,t2]);d=d[d[c+'ox']+d[c+'oy']>0].reset_index(drop=True);X=2*d[[t1,t2]].values-1;off=np.log(d[c+'ex']/d[c+'ey']).values;ox,oy=d[c+'ox'].values.astype(float),d[c+'oy'].values.astype(float)
    def f(w):
        b=np.zeros(2)
        for _ in range(30):
            q=expit(off+X@b);W_=w*(ox+oy)*q*(1-q);b+=np.clip(np.linalg.solve(X.T@(W_[:,None]*X)+1e-9*np.eye(2),X.T@(w*(ox-(ox+oy)*q))),-2,2)
        return b
    gi=pd.factorize(d.g)[0];n=gi.max()+1;rg=np.random.default_rng(1);b0=f(np.ones(len(d)));bs=np.array([f(np.bincount(rg.integers(0,n,n),minlength=n)[gi].astype(float)) for _ in range(B)])
    dd=bs[:,0]-bs[:,1];print(c,t1,'vs',t2,len(d),'joint',np.exp(b0).round(2),'ratio %.2f (%.2f-%.2f)'%(np.exp(b0[0]-b0[1]),*np.exp(np.percentile(dd,[2.5,97.5]))))
for d,l in((P6,'all'),(P6[P6.loeuf<.6],'LOEUF<.6')):
    print(l);dcomp(d,'mis','brain','heart');dcomp(d,'mis','brain','muscle')
for g in ['CAMK2D','CACNB1','DOCK6','GRIA1','ERBB4','DNM2']:
    for k in T.index[T.gene==g]:
        m=MX2.iloc[k];print('\n',g,A.exno[m.i],A.exno[m.j],T.A_annotation[k],T.B_annotation[k],'aa',prot(m.i)[0],prot(m.j)[0],'LOEUF',A.loeuf[m.i])
        for x in(m.i,m.j):
            z=Y2[(Y2.i==x)];print('  ',f'{A.s[x]}-{A.e[x]}',z.groupby('cls')[['obs','e']].sum().round(1).to_dict('index'),'AM mean',round(z.am.mean(),2),'mane tx',A.tx[x])
print(LR[LR.g=='CAMK2D'][['t','x','y','both','other','jun','pext']].round(2).to_string())
print(CV[(CV.g=='CAMK2D')&CV.plp][['pos','ref','alt','sig','star','dn']].to_string());print((CV.g=='CAMK2D').sum())
ex=A[(A.g=='CAMK2D')&(A.kind=='MANE')].sort_values('s');print(ex[['s','e','exno','L','med','brain'] if 'brain' in ex else ['s','e','exno','L','med']].to_string())