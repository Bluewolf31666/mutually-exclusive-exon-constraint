# Fetal and adult brain, neurons and glia (Rule 8 in Table S6), and a search of public databases for variants in exons missing from MANE (not part of the paper).
# Cells copied from the run record. They need variables left in memory by earlier code.

nd['key']=nd.gene+nd.exon_A+nd.exon_B
T2=T.copy();T2['key']=T2.gene+T2.exon_A+T2.exon_B
N=nd.drop_duplicates('key').set_index('key')
mp=dict(zip(zip(MX2.i,MX2.j),T2.key))
cols={'cx':'A_share_short-read motor cortex','fetal':'A_share_short-read brain, fetal cortex','neu':'A_share_short-read brain, adult neurons','oligo':'A_share_short-read brain, oligodendrocyte lineage','lbr':'A_share_long-read brain, adult, without GTEx ONT','hrt2':'A_share_short-read heart, adult','mus2':'A_share_short-read muscle, adult'}
P7=P6.copy();ky=[mp.get((a,b)) or mp.get((b,a)) for a,b in zip(P7.i,P7.j)]
flip=[mp.get((a,b)) is None for a,b in zip(P7.i,P7.j)]
for c,v in cols.items():
    x=np.array([N.loc[q,v] if q in N.index else np.nan for q in ky],float);P7[c]=np.where(flip,1-x,x)
print('unmatched',sum(q is None for q in ky),'flipped',sum(flip),'cor brain-cx',P7[['brain','cx']].corr().iloc[0,1])
print([c for c in P7.columns if c.startswith('syn')][:8])
def scomp(d,c,t,B=2000):
    d=d.dropna(subset=[t]);d=d[d[c+'ox']+d[c+'oy']>0].reset_index(drop=True);x=2*d[t].values-1;off=np.log(d[c+'ex']/d[c+'ey']).values;ox,oy=d[c+'ox'].values.astype(float),d[c+'oy'].values.astype(float)
    def f(w):
        b=0.
        for _ in range(30):
            q=expit(off+x*b);b+=np.clip((w*x*(ox-(ox+oy)*q)).sum()/((w*x*x*(ox+oy)*q*(1-q)).sum()+1e-9),-2,2)
        return b
    gi=pd.factorize(d.g)[0];n=gi.max()+1;rg=np.random.default_rng(1);bs=[f(np.bincount(rg.integers(0,n,n),minlength=n)[gi].astype(float)) for _ in range(B)]
    print(c,t,len(d),int((ox+oy).sum()),'%.2f (%.2f-%.2f)'%(np.exp(f(np.ones(len(d)))),*np.exp(np.percentile(bs,[2.5,97.5]))))
scomp(P7,'mis','brain')

# ---- next cell ----
S0=Y2[Y2.cls=='syn'].groupby('i').agg(o=('obs','sum'),e=('e','sum'))
for a,b in(('i','x'),('j','y')):
    P7['syno'+b]=P7[a].map(S0.o);P7['syne'+b]=P7[b_:=a].map(S0.e)
P7=P7.rename(columns={'synox':'synox'})
P8=P7.dropna(subset=['synox','synoy'])
import io,contextlib
def dc2(d,c,t1,t2,lab,B=2000):
    d=d.dropna(subset=[t1,t2]);d=d[d[c+'ox']+d[c+'oy']>0].reset_index(drop=True);X=2*d[[t1,t2]].values-1;off=np.log(d[c+'ex']/d[c+'ey']).values;ox,oy=d[c+'ox'].values.astype(float),d[c+'oy'].values.astype(float)
    def f(w):
        b=np.zeros(2)
        for _ in range(30):
            q=expit(off+X@b);W_=w*(ox+oy)*q*(1-q);b+=np.clip(np.linalg.solve(X.T@(W_[:,None]*X)+1e-9*np.eye(2),X.T@(w*(ox-(ox+oy)*q))),-2,2)
        return b
    gi=pd.factorize(d.g)[0];n=gi.max()+1;rg=np.random.default_rng(1);b0=f(np.ones(len(d)));bs=np.array([f(np.bincount(rg.integers(0,n,n),minlength=n)[gi].astype(float)) for _ in range(B)]);dd=bs[:,0]-bs[:,1]
    print(lab,c,t1,'vs',t2,len(d),'joint',[ '%.2f(%.2f-%.2f)'%(np.exp(b0[k]),*np.exp(np.percentile(bs[:,k],[2.5,97.5]))) for k in(0,1)],'ratio %.2f 95(%.2f-%.2f) 97.5(%.2f-%.2f)'%(np.exp(b0[0]-b0[1]),*np.exp(np.percentile(dd,[2.5,97.5])),*np.exp(np.percentile(dd,[1.25,98.75]))),'r',round(np.corrcoef(X.T)[0,1],2))
for d,l in((P7,'ALL'),(P7[P7.loeuf<.6],'LOEUF<.6')):
    print(l)
    for t in('cx','fetal','neu','oligo','hrt2','mus2'):scomp(d,'mis',t);scomp(d.dropna(subset=['synox','synoy']),'syn',t)
    dc2(d,'mis','fetal','cx',l);dc2(d,'mis','neu','oligo',l);dc2(d,'mis','cx','hrt2',l);dc2(d,'mis','cx','mus2',l)

# ---- next cell ----
import openpyxl
hits={}
for f in('m7','m5'):
    wb=openpyxl.load_workbook(f'/tmp/cs/zhou/{f}.xlsx',read_only=True);ws=wb.worksheets[0];it=ws.iter_rows(values_only=True);rowsf=[]
    head=None
    for r in it:
        if head is None:
            if r and sum(x is not None for x in r)>5:head=list(r)
            continue
        rowsf.append(r)
    d=pd.DataFrame(rowsf,columns=head);hits[f]=d;print(f,d.shape,head)

# ---- next cell ----
import subprocess,collections
gs=set(T.gene);v={}
p=subprocess.Popen(['bash','-c',"zcat /tmp/cs/zhou/v19.gz | awk -F'\\t' '$3==\"exon\"'"],stdout=subprocess.PIPE,text=True)
for l in p.stdout:
    c=l.split('\t',8);a=c[8];i=a.find('gene_name "')+11;g=a[i:a.index('"',i)]
    if g in gs or g in('H2AFY',):v.setdefault({'H2AFY':'MACROH2A1'}.get(g,g),set()).add((int(c[3]),int(c[4])))
off={};A38={}
for g in gs:
    a=set(zip(A.s[A.g==g].astype(int),A.e[A.g==g].astype(int)));A38[g]=a
    if g in v:
        L=collections.defaultdict(list)
        for s,e in v[g]:L[e-s].append(s)
        C=collections.Counter(s-x for x,e in a for s in L.get(e-x,[]));off[g]=C.most_common(1)[0] if C else None
print('no offset',[g for g in gs if not off.get(g)],'CAMK2D',off.get('CAMK2D'),'weak',{g:o for g,o in off.items() if o and o[1]<3})
DN=pd.concat([hits['m7'].assign(src='NDD'),hits['m5'].assign(src='ASD')]);DN=DN.drop_duplicates(['IID','Chrom','Position','Ref','Alt']);print(DN.Pheno.value_counts().to_dict(),DN.src.value_counts().to_dict())
DN['ch']='chr'+DN.Chrom.astype(str).str.replace('chr','');out=[]
for k in T.index:
    g=T.gene[k]
    if not off.get(g):continue
    m=MX2.iloc[k];d=DN[(DN.ch==T.chrom[k])]
    for x,l in((m.i,T.A_annotation[k]),(m.j,T.B_annotation[k])):
        o=off[g][0];z=d[(d.Position.astype(int)>=A.s[x]+o-2)&(d.Position.astype(int)<=A.e[x]+o+2)]
        for r in z.itertuples():out.append((g,f'{A.s[x]}-{A.e[x]}',l,r.src,r.Cohort,r.Pheno,r.Position-o,r.Ref,r.Alt,r.GeneEff,r.AAChg,r.TransEffs,N.loc[T2.key[k],'A_share_short-read motor cortex']if x==m.i else 1-N.loc[T2.key[k],'A_share_short-read motor cortex']))
DH=pd.DataFrame(out,columns='g ex annot src cohort pheno pos38 ref alt eff aa teff cortex_share'.split()).drop_duplicates(['g','ex','pos38','alt','cohort','pheno']);DH['teff']=DH.teff.astype(str).str[:60]
print(len(DH),DH.groupby(['annot','pheno']).size().to_dict());print(DH[(DH.annot=='outside MANE')|DH.g.isin(G15)].drop(columns=['src']).to_string())
print('all DNVs in CAMK2D,CACNB1');print(DN[DN.HGNC.isin(['CAMK2D','CACNB1'])][['Cohort','Pheno','Chrom','Position','Ref','Alt','GeneEff','AAChg']].to_string())

# ---- next cell ----
def pt(d,t1,t2):
    d=d.dropna(subset=[t1,t2]);X=2*d[[t1,t2]].values-1;off_=np.log(d['misex']/d['misey']).values;ox,oy=d.misox.values.astype(float),d.misoy.values.astype(float);b=np.zeros(2)
    for _ in range(30):
        q=expit(off_+X@b);W_=(ox+oy)*q*(1-q);b+=np.clip(np.linalg.solve(X.T@(W_[:,None]*X)+1e-9*np.eye(2),X.T@(ox-(ox+oy)*q)),-2,2)
    return np.exp(b[0]-b[1])
Pm=P7[P7.misox+P7.misoy>0]
for a,b in(('fetal','cx'),('neu','oligo'),('cx','hrt2'),('cx','mus2')):
    l=sorted((round(pt(Pm[Pm.g!=g],a,b),2),g) for g in Pm.g.unique());print(a,b,round(pt(Pm,a,b),2),l[:3],l[-3:])
ch=['ion','CACN','SCN','GRI','KCN','RYR'];nc=Pm[~Pm.g.str.match('CACN|SCN|GRI|KCN|RYR')];print('no channels',[round(pt(nc,a,b),2) for a,b in(('fetal','cx'),('neu','oligo'))],len(nc))
P7['flr']=[N.loc[q,'A_share_long-read brain, fetal'] for q in ky]
dc2(P7,'mis','flr','lbr','long-read')
o=(P7.fetal-P7.cx).abs();print('|fetal-adult|>.4',(o>.4).sum(),P7[o>.4][['g','fetal','cx','misox','misex','misoy','misey']].round(2).to_string())

# ---- next cell ----
rows=[];cc=['A_share_short-read motor cortex','A_share_short-read brain, fetal cortex','A_share_short-read heart, adult','A_share_short-read muscle, adult','A_share_short-read liver, adult']
for k in T.index:
    m=MX2.iloc[k]
    for x,l,fl in((m.i,T.A_annotation[k],0),(m.j,T.B_annotation[k],1)):
        if l!='outside MANE':continue
        z=CV[(CV.g==T.gene[k])&(CV.pos>=A.s[x]-2)&(CV.pos<=A.e[x]+2)];sh=[N.loc[T2.key[k],c] for c in cc];sh=[round(1-s if fl else s,2) for s in sh]
        for r in z[z.plp].itertuples():rows.append((T.gene[k],f'{A.s[x]}-{A.e[x]}',r.vid,r.pos,r.ref[:12],r.alt[:12],r.sig[:26],r.star,r.mc.replace('SO:000','')[:60],r.dn[:70],*sh))
O=pd.DataFrame(rows,columns='g ex vid pos ref alt sig star mc dn cortex fetal heart muscle liver'.split()).drop_duplicates(['vid']);print(len(O),O.groupby('g').size().to_dict());print(O.to_string())
for g,p in(('GRIA2',157361561),('GRIA2',157361574),('FYN',111699538),('CALU',128754573),('TCF3',1612321),('PMF1',156225582)):
    print(g,p,CV[(CV.g==g)&(CV.pos==p)][['vid','ref','alt','sig','star','mc','dn']].values.tolist())