# Exon use measured again with VastDB (Rule 10 in Table S6). psi.tab is the VastDB table PSI_TABLE-hg38.tab.
# The first cell stopped at run(M,[heart]) because of a repeated name. The second cell renames it and continues.

import pandas as pd,numpy as np,re
from scipy.special import expit
D='PROJECT/case-search/tables/'
S=pd.read_csv(D+'swap_pairs.csv');W=pd.read_csv(D+'why_tests_by_pair.csv')
ex=set(S.chrom+':'+S.exon_A)|set(S.chrom+':'+S.exon_B)
G=dict(adult_brain=['Cortex','Frontal_Gyrus_old','Frontal_Gyrus_young','Sup_Temporal_Gyrus','Whole_Brain_b','Cerebellum_a','Cerebellum_c'],
 fetal_brain=['Embr_Cortex_13_17wpc','Embr_Forebrain_9_12wpc','Embr_Forebrain_St13_14','Embr_Forebrain_St17_20','Embr_Forebrain_St22_23'],
 neuron=['Neurons','Neurons_Cortex_KCl_0h','Neurons_Cortex_KCl_1h','Neurons_Cortex_KCl_6h'],oligo=['Oligodendrocytes'],
 heart=['Heart_a','Heart_b','Heart_c'],muscle=['Muscle_b','Muscle_d','Muscle_e'],liver=['Liver_a','Liver_b','Liver_c'],retina=['Retina_a','Retina_macular','Retina_peripheral'])
H=None;R={}
with open('/tmp/vdb/psi.tab') as f:
    H=f.readline().rstrip('\n').split('\t')
    ps=[i for i in range(6,len(H)) if not H[i].endswith('-Q')]
    qi={H[i]:i for i in range(len(H))}
    for l in f:
        c=l[:200].split('\t',4)
        if c[2] in ex and c[1].startswith('HsaEX'):
            c=l.rstrip('\n').split('\t');v=np.array([float(c[i]) if c[i] not in('NA','NAnew3','') and c[qi[H[i]+'-Q']].split(',')[0] in('LOW','OK','SOK') else np.nan for i in ps])
            if c[2] not in R or np.isfinite(v).sum()>np.isfinite(R[c[2]][1]).sum():R[c[2]]=(c[1],v)
names=[H[i] for i in ps];print(len(names),len(ex),len(R))
rows=[];full={}
for r in S.itertuples():
    a,b=R.get(r.chrom+':'+r.exon_A),R.get(r.chrom+':'+r.exon_B);d=dict(gene=r.gene,chrom=r.chrom,exon_A=r.exon_A,exon_B=r.exon_B,event_A=a and a[0],event_B=b and b[0],identity=r.protein_identity,gtex_brain=r.A_share_junction_brain,gtex_heart=r.A_share_junction_heart,gtex_muscle=r.A_share_junction_muscle,gtex_liver=r.A_share_junction_liver)
    if a and b:
        t=a[1]+b[1];s=np.where(t>=20,a[1]/np.where(t>0,t,1),np.nan);full[r.gene+r.exon_A]=(a[1],b[1],s)
        for g,m in G.items():
            x=s[[names.index(q) for q in m]];d[g]=np.nanmean(x) if np.isfinite(x).any() else np.nan;d['n_'+g]=int(np.isfinite(x).sum())
        d['median_sum']=np.nanmedian(t) if np.isfinite(t).any() else np.nan
    rows.append(d)
V=pd.DataFrame(rows);print('both exons',V.event_B.notna().mul(V.event_A.notna()).sum());print(V[list(G)].notna().sum().to_dict(),V.median_sum.describe().round(0).to_dict())
for v,g in(('adult_brain','gtex_brain'),('heart','gtex_heart'),('muscle','gtex_muscle'),('liver','gtex_liver')):
    z=V.dropna(subset=[v,g]);q=z[((z[v]-.5).abs()>.2)&((z[g]-.5).abs()>.2)];print(v,len(z),'r %.3f'%z[v].corr(z[g]),'opposite',((q[v]>.5)!=(q[g]>.5)).sum(),'of',len(q),list(q.gene[(q[v]>.5)!=(q[g]>.5)]))
# join variants
V['k']=range(len(V));out=[]
for w in W.itertuples():
    c=V[V.gene==w.g];best=min(((abs(w.brain-x.gtex_brain)+(abs(w.heart-x.gtex_heart) if w.heart==w.heart and x.gtex_heart==x.gtex_heart else 0),x.k,0) for x in c.itertuples()),default=None)
    alt=min(((abs(1-w.brain-x.gtex_brain)+(abs(1-w.heart-x.gtex_heart) if w.heart==w.heart and x.gtex_heart==x.gtex_heart else 0),x.k,1) for x in c.itertuples()),default=None)
    out.append((*best,alt[0]))
W['k']=[o[1] for o in out];W['dist']=[o[0] for o in out];print('max dist',W.dist.max(),'dup',W.k.duplicated().sum(),W[W.dist>.01][['g','brain','dist']].values.tolist())
M=W.merge(V.drop(columns=['gene']),on='k')
def fit(d,ts,w=None):
    X=2*d[ts].values-1;off=np.log(d.misox*0+d.misex/d.misey).values;ox=d.misox.values.astype(float);n=ox+d.misoy.values;w=np.ones(len(d)) if w is None else w;b=np.zeros(len(ts))
    for _ in range(30):
        q=expit(off+X@b);b+=np.clip(np.linalg.solve(X.T@((w*n*q*(1-q))[:,None]*X)+1e-9*np.eye(len(ts)),X.T@(w*(ox-n*q))),-2,2)
    return b
def run(d,ts,lab,B=2000):
    d=d.dropna(subset=ts);d=d[d.misox+d.misoy>0].reset_index(drop=True);gi=pd.factorize(d.g)[0];n=gi.max()+1;rg=np.random.default_rng(1);b=fit(d,ts);bs=np.array([fit(d,ts,np.bincount(rg.integers(0,n,n),minlength=n)[gi].astype(float)) for _ in range(B)])
    s=f'{lab} n={len(d)} '+' '.join('%s %.2f (%.2f-%.2f)'%(t,np.exp(b[i]),*np.exp(np.percentile(bs[:,i],[2.5,97.5]))) for i,t in enumerate(ts))
    if len(ts)==2:s+=' ratio %.2f 97.5%%(%.2f-%.2f)'%(np.exp(b[0]-b[1]),*np.exp(np.percentile(bs[:,0]-bs[:,1],[1.25,98.75])))
    print(s)
run(W.rename(columns={}),['brain'],'GTEx orig')
for t in('adult_brain','heart','muscle','retina'):run(M,[t],'V1' if t=='adult_brain' else 'expl')
run(M[M.adult_brain.notna()],['brain'],'GTEx same pairs')
run(M,['fetal_brain','adult_brain'],'B2');run(M,['neuron','oligo'],'B3')
run(M[M.loeuf<.6],['adult_brain'],'LOEUF<.6')
print(V[V.gene.isin(['PHKB','CAMK2D','CACNB1','COL13A1'])].round(3).T.to_string())
V.drop(columns='k').to_csv(D+'vastdb_swap_pairs.csv',index=False)


# ---- next cell ----

M=M.rename(columns={'heart_y':'v_heart','muscle_y':'v_muscle'})
for t in('v_heart','v_muscle','retina'):run(M,[t],'expl')
run(M[M.adult_brain.notna()],['brain'],'GTEx same pairs')
run(M,['fetal_brain','adult_brain'],'B2');run(M,['neuron','oligo'],'B3')
run(M[M.loeuf<.6],['adult_brain'],'LOEUF<.6')
run(M,['adult_brain','v_heart'],'expl');run(M,['adult_brain','v_muscle'],'expl')
Z=M[M.adult_brain.notna()&(M.misox+M.misoy>0)];l=sorted((round(float(np.exp(fit(Z[Z.g!=g],['adult_brain'])[0])),3),g) for g in Z.g.unique());print('loo',l[:2],l[-2:])
print(V[V.gene.isin(['PHKB','CAMK2D','CACNB1','COL13A1'])].drop(columns='k').round(3).T.to_string())
print(V[(V.adult_brain-V.gtex_brain).abs()>.25][['gene','exon_A','exon_B','adult_brain','n_adult_brain','gtex_brain','median_sum']].round(2).to_string())
for q in ('EYA4','COL13A1','PHKB'):
    for k,f in full.items():
        if k.startswith(q):
            print(k);print(' '.join(f'{n}:{a:.0f}/{b:.0f}' for n,a,b in zip(names,f[0],f[1]) if a==a and b==b and (q!='PHKB' or n[:4] in('Live','Musc','Hear','Cort'))))
V.drop(columns='k').to_csv(D+'vastdb_swap_pairs.csv',index=False)
