"""Exon use, pext, roles (swap pairs / cassettes) and ClinVar counts. Rules: Table S6.
Inputs: MANE v1.5, GENCODE v50, GTEx v10 junctions summed by tissue (ja/jb.tsv), pext v10 (ex.*, mx.*), ClinVar 2026-12-21 (CV.pkl)."""
import pickle,gzip,collections,warnings,numpy as np,pandas as pd;warnings.simplefilter('ignore')
A,jx=pickle.load(open('/tmp/gt/jx.pkl','rb'));A,PS,RAW,REL,TN,mt=pd.read_pickle('/tmp/cs/use.pkl');REL.index=RAW.index=A.index
M_t,G_t=pickle.load(open('/tmp/gt/G.pkl','rb'))
JJ=[]
for f in('ja','jb'):
    h=open(f'/tmp/gt/{f}.tsv').read(30000).split('\n');T2=h[0].split('\t')[1:];n2=np.array(h[1].split('\t')[1:],float)
    d=pd.read_csv(f'/tmp/gt/{f}.tsv',sep='\t',skiprows=2,header=None,index_col=0);JJ.append(d)
J=pd.concat(JJ);kp=[T2.index(t) for t in TN];JM=J.values[:,kp].astype(float);nk=n2[kp];ji={x:i for i,x in enumerate(J.index)}
hp=pickle.load(open('/tmp/dt/hpo.pkl','rb'))
GRP={'brain':[t for t in TN if t.startswith('Brain')],'nerve':['Nerve - Tibial'],'heart':[t for t in TN if t.startswith('Heart')],'vessel':[t for t in TN if t.startswith('Artery')],'muscle':['Muscle - Skeletal'],'liver':['Liver'],'kidney':['Kidney - Cortex'],'lung':['Lung'],'skin':[t for t in TN if t.startswith('Skin')],'blood_immune':['Whole Blood','Spleen'],'gut':[t for t in TN if t.split(' ')[0] in('Colon','Esophagus','Stomach','Small')],'thyroid':['Thyroid'],'adrenal':['Adrenal Gland'],'pituitary':['Pituitary'],'pancreas':['Pancreas'],'testis':['Testis'],'ovary':['Ovary'],'adipose':[t for t in TN if t.startswith('Adipose')],'breast':['Breast - Mammary Tissue']}
def dt(g):
    a=hp.get(g)
    if not a or not a['p']:return None
    k,p=min(a['p'].items(),key=lambda x:x[1]);return k if p<1e-3 else None
A['dt']=A.g.map({g:dt(g) for g in A.g.unique()})
idx={(c,s,e,st):i for i,(c,s,e,st) in enumerate(zip(A.ch,A.s,A.e,A.st))}
def jv(ch,a,b,st):
    k=f'{ch}:{a+1}-{b-1}:{st}';return JM[ji[k]] if k in ji else np.zeros(JM.shape[1])
don=collections.defaultdict(list);acc=collections.defaultdict(list);tot_=JM.sum(1)
for k,i in ji.items():
    c_,p_,st=k.split(':');a,b=map(int,p_.split('-'));don[(c_,a-1,st)].append((b+1,tot_[i]));acc[(c_,b+1,st)].append((a-1,tot_[i]))
bygene=collections.defaultdict(list)
for src in(G_t,M_t):
    for t,r in src.items():bygene[r['id']].append(sorted(r['ex']))
R=[];SH={}
for r in M_t.values():
    gid,g,ch,st=r['id'],r['g'],r['ch'],r['st'];nb=collections.defaultdict(set)
    for ex in bygene[gid]:
        for i in range(1,len(ex)-1):nb[ex[i]].add((ex[i-1][1],ex[i+1][0]))
    bn=collections.defaultdict(set)
    for k in nb:
        if (ch,*k,st) in idx:
            for n in nb[k]:bn[n].add(k)
    pf=collections.defaultdict(set)
    for n,S in bn.items():
        S=sorted(S)
        for i in range(len(S)):
            for j in range(i+1,len(S)):
                if S[i][1]<S[j][0] and (S[i][1]-S[i][0]-S[j][1]+S[j][0])%3==0:pf[(S[i],S[j])].add(n)
    for (x,y),F in pf.items():
        best=None
        for a,b in F:
            X_=(jv(ch,a,x[0],st)+jv(ch,x[1],b,st))/2;Y_=(jv(ch,a,y[0],st)+jv(ch,y[1],b,st))/2;xy=jv(ch,x[1],y[0],st);sk=jv(ch,a,b,st);tot=X_+Y_+xy+sk;o=tot/nk>=1
            if o.sum()<3:continue
            T_=tot[o].sum();rep=(X_+Y_)[o].sum()/T_;xs,ys=X_[o].sum()/T_,Y_[o].sum()/T_
            if rep<.9 or min(xs,ys)<.02:continue
            if best is None or T_>best[0]:best=(T_,rep,xs,ys,np.where(o,X_/np.maximum(tot,1e-9),np.nan),np.where(o,Y_/np.maximum(tot,1e-9),np.nan),int(o.sum()),a,b)
        if best is None:continue
        d=don.get((ch,x[1],st),[]);t=sum(n for _,n in d);py=sum(n for b,n in d if b>y[1])/t if t else 0
        d=acc.get((ch,y[0],st),[]);t=sum(n for _,n in d);px=sum(n for a,n in d if a<x[0])/t if t else 0
        if py<.9 or px<.9:continue
        i,j=idx[(ch,*x,st)],idx[(ch,*y,st)]
        for q,v in((i,best[4]),(j,best[5])):
            if q not in SH or np.isfinite(v).sum()>np.isfinite(SH[q]).sum():SH[q]=v
        R.append((gid,g,ch,st,*x,*y,x[1]-x[0]+1,y[1]-y[0]+1,best[6],best[1],best[2],best[3],i,j))
MX2=pd.DataFrame(R,columns='gid g ch st x0 x1 y0 y1 Lx Ly nt rep xshare yshare i j'.split())
for i,v in SH.items():PS.loc[i]=v          # swap exons: share of the slot, not include/skip
GU=pd.DataFrame({k:PS[v].median(axis=1) for k,v in GRP.items()});GP=pd.DataFrame({k:REL[[mt[TN.index(t)] for t in v if mt[TN.index(t)]]].median(axis=1) for k,v in GRP.items()})
A['med']=PS.median(axis=1);A['nt']=PS.notna().sum(1);A['umax']=GU.max(axis=1);A['utop']=GU.fillna(-1).idxmax(axis=1);A['ptop']=[GP.at[i,t] for i,t in zip(A.index,A.utop)];A['prel']=REL['mean']
A['ud']=[GU.at[i,t] if t in GRP else np.nan for i,t in zip(A.index,A.dt)];A['pd_']=[GP.at[i,t] if t in GRP else np.nan for i,t in zip(A.index,A.dt)]
low=(A.med<.9)&(A.nt>=3);A['role']='always';A.loc[low&(A.L%3==0),'role']='cassette3';A.loc[low&(A.L%3!=0),'role']='cassetteX';A.loc[list(SH),'role']='swap'
ct=pd.read_csv('/tmp/cs/cons.tsv',sep='\t',usecols=['gene','transcript','mane_select','lof.oe_ci.upper'],low_memory=False)
ct=ct[(ct.mane_select.astype(str).str.lower()=='true')&ct.transcript.str.startswith('ENST')].drop_duplicates('gene').set_index('gene')['lof.oe_ci.upper'];A['loeuf']=A.g.map(ct)
if __name__=='__main__':
    pd.to_pickle((A,MX2,GU,GP,PS,REL),'/tmp/cs/roles.pkl');print(len(MX2),MX2.g.nunique(),A.role.value_counts().to_dict())
    T=pd.read_pickle('/tmp/cs/TT.pkl');print('fetched swap',(T.role=='swap').sum(),'now needed',len([i for i in SH if A.loeuf[i]<.6 and A.nt[i]>=3 and A.ch[i]!='chrX' and i not in T.index]))
    q=A[(A.role=='swap')];print(q.groupby('kind').med.describe().round(2).to_string())
