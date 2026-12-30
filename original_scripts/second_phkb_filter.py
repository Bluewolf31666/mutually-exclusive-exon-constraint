import json,pickle,collections,numpy as np,pandas as pd,warnings;warnings.simplefilter('ignore')
B='PROJECT/case-search/tables/'
V,sub=json.load(open('/tmp/phkb/scan.json'));V=[v for v in V if not v['shared']]
S=pd.read_csv(B+'swap_pairs.csv');N=pd.read_csv('PROJECT/public-data/swap_pairs_new_data.csv');W=pd.read_csv(B+'vastdb_swap_pairs.csv');DT=pd.read_csv(B+'second_phkb_disease_tissue.csv').set_index('gene').fillna('')
A,MX,GU,GP,PS,REL=pd.read_pickle('/tmp/cs/roles.pkl');ix={(c,s,e):i for i,c,s,e in zip(A.index,A.ch,A.s,A.e)}
p=lambda x:tuple(map(int,x.split('-')))
grp={'Cortex':'brain','Cerebell':'brain','Heart - Left':'heart','Muscle':'muscle','Liver':'liver'}
def use(k,side):
    r=S.iloc[k];i,j=ix[(r.chrom,*p(r.exon_A))],ix[(r.chrom,*p(r.exon_B))];t=PS.loc[i]+PS.loc[j];a=PS.loc[i]/t.where(t>0);a=a if side=='A' else 1-a
    out={}
    for q in filter(None,DT.gtex_tissues[r.gene].split(';')):
        c=[x for x in PS.columns if q in str(x) and not(q=='Cortex' and 'Brain' not in str(x))];out[q]=float(np.nanmedian(a[c].astype(float))) if c else np.nan
    n=N[(N.exon_A==r.exon_A)&(N.exon_B==r.exon_B)&(N.gene==r.gene)].iloc[0];w=W[(W.exon_A==r.exon_A)&(W.exon_B==r.exon_B)&(W.gene==r.gene)];o={}
    for q in out:
        g=grp.get(q)
        if not g:continue
        for lab,c in(('long',f'long-read {g}, adult'),):
            if n[f'reads_{c}']>=10:x=n[f'A_share_{c}'];o[f'{lab} {g}']=(round(x if side=='A' else 1-x,3),int(n[f'reads_{c}']))
        c='adult_brain' if g=='brain' else g
        if len(w) and pd.notna(w.iloc[0].get(c)):x=w.iloc[0][c];o[f'vast {g}']=round(x if side=='A' else 1-x,3)
    return out,o
if isinstance(PS.columns[0],(int,np.integer)):PS.columns=pd.read_pickle('/tmp/cs/use.pkl')[4]
R=[];cache={}
star=lambda r:4 if 'practice' in r else 3 if 'expert' in r else 2 if 'multiple_submitters' in r else 1 if 'criteria_provided' in r else 0
for v in V:
    k=(v['pair'],v['side'])
    if k not in cache:cache[k]=use(*k)
    u,o=cache[k];u={a:round(b,3) for a,b in u.items() if b==b};lab={x['by'] for x in sub.get(v['vid'],[])}
    m=max(u.values()) if u else np.nan
    cls='cannot judge' if not u else 'low' if m<.1 else 'borderline' if m<.2 else 'used'
    if cls=='low' and any((x[0] if isinstance(x,tuple) else x)>=.5 for x in o.values()):cls='contradicted'
    R.append({**{a:v[a] for a in('gene','pair','side','exon','annotation','vid','pos','ref','alt','mc','sig','rev','disease')},'use':json.dumps(u),'other':json.dumps(o),'unmeasured':DT.unmeasured[v['gene']],'class':cls,'stars':star(v['rev']),'n_labs':len(lab),'labs':'; '.join(sorted(lab))})
R=pd.DataFrame(R);R.to_csv(B+'second_phkb_scan.csv',index=False)
U=R.drop_duplicates('vid');print(len(U));print(R.groupby('class').agg(v=('vid','nunique'),g=('gene','nunique'),p=('pair','nunique')))
R['weak']=(R.stars<=1)&(R.n_labs==1);print(R.groupby('class').agg(v=('vid','nunique'),weak=('weak','sum')))
pd.set_option('display.width',250,'display.max_colwidth',120)
print(R.groupby(['class','gene','pair','side','annotation','use','other']).agg(n=('vid','nunique'),weak=('weak','sum')).reset_index().to_string())
L=R[R['class'].isin(['low','borderline','contradicted'])]
for _,r in L.iterrows():
    print('\n##',r['class'],r.gene,r.side,r.vid,r.pos,r.ref,r.alt,r.mc,r.sig,r.stars,r.n_labs,r.disease,r.unmeasured)
    for x in sub.get(r.vid,[]):print('  -',x['by'],x['sig'],x['date'],x['scv'],x['desc'][:1500])
