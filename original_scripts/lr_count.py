import pysam,json,os,collections,pandas as pd,numpy as np,sys
from concurrent.futures import ProcessPoolExecutor
W='/tmp/cs/lr';A,MX2,GU,GP,PS,REL=pd.read_pickle('/tmp/cs/roles.pkl');F=pd.read_pickle('/tmp/cs/F.pkl')
P=[(k,m.g,m.ch,m.x0,m.x1,m.y0,m.y1) for k,m in enumerate(MX2.itertuples())]
bych=collections.defaultdict(list)
for p in P:bych[p[2]].append(p)
def blocks(r):
    # exon blocks: join D, split at N
    b=[];s=p=r.reference_start+1
    for op,n in r.cigartuples:
        if op in(0,7,8,2):p+=n
        elif op==3:b.append((s,p-1));p+=n;s=p
    b.append((s,p-1));return b
def hit(b,a,e):
    # internal block matching the exon within 5 nt at both edges
    return any(abs(x-a)<=5 and abs(y-e)<=5 for x,y in b[1:-1])
def ov(b,a,e):return sum(max(0,min(y,e)-max(x,a)+1) for x,y in b)/(e-a+1)
def one(a):
    C=collections.Counter()
    for r in pysam.AlignmentFile(f'{W}/{a}.bam','rb'):
        L=bych.get(r.reference_name)
        if not L or r.mapping_quality<20:continue
        s,e=r.reference_start+1,r.reference_end;b=None
        for k,g,ch,x0,x1,y0,y1 in L:
            if s<x0 and e>y1:
                b=b or blocks(r);hx,hy=hit(b,x0,x1),hit(b,y0,y1)
                if hx and ov(b,y0,y1)<.2:C[(k,'x')]+=1
                elif hy and ov(b,x0,x1)<.2:C[(k,'y')]+=1
                elif hx and hy:C[(k,'both')]+=1
                else:C[(k,'other')]+=1
    return a,C
M={x[0]:x[1] for x in json.load(open(W+'/files.json'))};done=[a for a in M if os.path.exists(f'{W}/{a}.bam')]
with ProcessPoolExecutor(3) as Q:R=dict(Q.map(one,done))
T=collections.Counter()
for a,C in R.items():
    for (k,c),n in C.items():T[(k,M[a],c)]+=n
mp={'heart':'heart','brain':'brain','lung':'lung','muscle':'muscle','vessels':'vessel','adrenal_gland':'adrenal','colon':'gut','ovary':'ovary','liver':'liver','kidney':'kidney','adipose':'adipose'}
rows=[]
for k,m in enumerate(MX2.itertuples()):
    for s,t in mp.items():
        x,y=T[(k,s,'x')],T[(k,s,'y')]
        if x+y==0:continue
        q=F[(F.i==m.i)&(F.j==m.j)&(F.t==t)]
        if len(q):rows.append((k,m.g,m.Lx,m.Ly,q.id.iloc[0],t,x,y,T[(k,s,'both')],T[(k,s,'other')],x/(x+y),q.jun.iloc[0],q.pext.iloc[0]))
L=pd.DataFrame(rows,columns='k g Lx Ly id t x y both other lr jun pext'.split());L.to_pickle('/tmp/cs/LR.pkl')
print(len(done),'libraries',pd.Series([M[a] for a in done]).value_counts().to_dict())
Z=L[(L.x+L.y>=20)].dropna(subset=['pext','jun']);print('pair-tissue >=20 reads',len(Z),Z.k.nunique(),'abs err junction',(Z.lr-Z.jun).abs().median().round(3),'pext',(Z.lr-Z.pext).abs().median().round(3),'spearman',Z[['lr','jun','pext']].corr('spearman').round(3).iloc[0].tolist())
D=Z[(Z.jun-Z.pext).abs()>=.2].assign(w=lambda z:((z.jun-z.lr).abs()<(z.pext-z.lr).abs())*1.)
rg=np.random.default_rng(1)
def boot(D):
    g=[q.w.values for _,q in D.groupby('k')];b=[np.concatenate([g[i] for i in rg.integers(0,len(g),len(g))]).mean() for _ in range(2000)];return f'{D.w.mean():.1%} ({np.percentile(b,2.5):.1%}-{np.percentile(b,97.5):.1%}) pair-tissue {len(D)} pairs {len(g)}'
print('DECIDING junction closer:',boot(D));h=D[D.id>=.3];print('homologous twins only',boot(h))
B=Z[(Z.jun-.5)*(Z.pext-.5)<0];B=B[(B.jun-.5).abs()>=.2];print('opposite dominant twin: long read sides with junction',((B.lr-.5)*(B.jun-.5)>0).sum(),len(B),B.k.nunique())
print(D.round(2).sort_values('g').to_string(index=False))
foc=['SCN8A','CACNA1D','CACNA1C','TPM1','EYA4','SLC25A3','DNM1','PHKB','CACNA1A','GRIA2','SCN5A','SCN2A','SNAP25','NEB','SLC39A14','TPM2','DNM2','ACTN4','PKM','FGFR2']
print(L[L.g.isin(foc)&(L.x+L.y>=5)].round(2).to_string(index=False))
