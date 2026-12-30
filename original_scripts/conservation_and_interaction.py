# Cells for missense against synonymous variants, dN/dS counts and phyloP (Rule 11 in Table S6). Need the intermediate files in /tmp/cs and NCBI RefSeq transcripts extracted by orthologs_extract.py.

import pandas as pd,numpy as np,pickle,gzip,re,collections
P=pd.read_csv('PROJECT/case-search/tables/paired_coding_variants.csv')
src=open('/tmp/cs/homolog.py').read().split('import difflib')[0];print(src[:2500])
print(open('/tmp/cs/role_test.py').read().split('g=X.groupby')[0][:3000])
t=pickle.load(open('/tmp/cs/ex_t.pkl','rb'));v=pickle.load(open('/tmp/cs/ex_v.pkl','rb'));print(len(t),t[:2],len(v[0]),v[0][:2])
print(len(P),P.A[0]);X=pickle.load(open('/tmp/cs/XS.pkl','rb'));print(type(X),list(X.items())[:1] if isinstance(X,dict) else X.head())


# ---- next cell ----

import subprocess,sys
ns={};exec(open('/tmp/cs/homolog.py').read().split('import difflib')[0],ns)
A,MX2,XS,ph,cod,rc,prot=[ns[k] for k in('A','MX2','XS','ph','cod','rc','prot')]
n2={};exec(open('/tmp/cs/role_test.py').read().split('g=X.groupby')[0].replace('statsmodels.api as sm,re','re'),n2);rate=n2['r']
OV=v[0];an=pd.Series([x[6] for x in OV]).groupby(pd.Series([x[0] for x in OV])).median();ok={(x[0],x[1],x[3]) for x in OV if x[4]=='PASS' and x[5]>0}
S=sorted(set(MX2.i)|set(MX2.j));rw=[];EX={}
for i in S:
    a=A.loc[i]
    if a.ch in('chrX','chrY') or an.get(i,0)<1e6 or not ph[i]:continue
    s=XS[i];fw=s if a.st=='+' else rc(s);n=int(a.e-a.s+1);o=(3-ph[i].most_common(1)[0][0])%3;ex=fw[3:3+n];EX[i]=(ex,o)
    for k in range(1,n-3):
        j=(k-o)//3;c0=o+3*j
        if j<0 or c0+3>n:continue
        cd=ex[c0:c0+3];w=(k-o)%3;ctx=fw[3+k-1:3+k+2];pos=a.s+k if a.st=='+' else a.e-k
        for b in 'ACGT':
            if b==ex[k]:continue
            a2=cod[cd[:w]+b+cd[w+1:]];cls='syn' if a2==cod[cd] else 'lof' if a2=='*' else 'mis'
            rv=ctx[1] in 'AG';mt=(rc(ctx) if rv else ctx)+'>'+(rc(b) if rv else b)
            rw.append((i,cls,j,mt,rate[mt],(i,pos,b if a.st=='+' else rc(b)) in ok))
Y=pd.DataFrame(rw,columns='i cls j mt e obs'.split());Y['cpg']=Y.mt.str.match('.CG>T')
print(Y.groupby(['cls','cpg'])[['obs','e']].sum().assign(r=lambda z:z.obs/z.e))
key={f'{r.ch}:{r.x0}-{r.x1}|{r.ch}:{r.y0}-{r.y1}':(r.i,r.j) for r in MX2.itertuples()}
P['i'],P['j']=zip(*[key[a+'|'+b] for a,b in zip(P.A,P.B)])
VD=pd.read_csv('PROJECT/case-search/tables/vastdb_swap_pairs.csv');vk={f'{r.chrom}:{r.exon_A}|{r.chrom}:{r.exon_B}':r for r in VD.itertuples()}
P['vbrain']=[vk[k].adult_brain if (k:=a+'|'+b) in vk else np.nan for a,b in zip(P.A,P.B)]
print(P.vbrain.notna().sum(),P.brain.notna().sum())
from scipy.special import expit
G=Y.groupby(['i','cls','cpg'])[['obs','e']].sum()
def strat(cs,P=P,G=G):
    out=[]
    for q,r in enumerate(P.itertuples()):
        for s,(c,cp) in enumerate(cs):
            a=G.loc[(r.i,c,cp)] if (r.i,c,cp) in G.index else None;b=G.loc[(r.j,c,cp)] if (r.j,c,cp) in G.index else None
            if a is None or b is None or a.e<=0 or b.e<=0 or a.obs+b.obs==0:continue
            out.append((q,c,cp,a.obs,b.obs,np.log(a.e/b.e)))
    return pd.DataFrame(out,columns='q c s ox oy off'.split())
def inter(D,P,t,num,lab,B=2000):
    """conditional binomial; slope for reference class and extra slope for num class; gene bootstrap"""
    x=2*P[t].values-1;D=D[np.isfinite(x[D.q.values])];X0=x[D.q.values];Z=(D.c==num).values.astype(float);X=np.c_[X0*(1-Z),X0*Z];n=(D.ox+D.oy).values.astype(float);ox=D.ox.values.astype(float);off=D.off.values
    gi=pd.factorize(P.g.values[D.q.values])[0];K=gi.max()+1;rg=np.random.default_rng(1)
    def f(w):
        b=np.zeros(2)
        for _ in range(25):
            q=expit(off+X@b);b+=np.clip(np.linalg.solve(X.T@((w*n*q*(1-q))[:,None]*X)+1e-9*np.eye(2),X.T@(w*(ox-n*q))),-2,2)
        return b
    b=f(np.ones(len(D)));bs=np.array([f(np.bincount(rg.integers(0,K,K),minlength=K)[gi].astype(float)) for _ in range(B)]);q=lambda v:'%.2f-%.2f'%tuple(np.exp(np.percentile(v,[2.5,97.5])))
    print(f'{lab} [{t}] pairs {D.q.nunique()} genes {K} | {num} {np.exp(b[1]):.2f} ({q(bs[:,1])}) | ref {np.exp(b[0]):.2f} ({q(bs[:,0])}) | ratio {np.exp(b[1]-b[0]):.2f} ({q(bs[:,1]-bs[:,0])}) p={2*min((bs[:,1]>bs[:,0]).mean(),(bs[:,1]<bs[:,0]).mean()):.3f}',flush=True)
D1=strat([(c,s) for c in('mis','syn') for s in(True,False)])
for t in('brain','vbrain','heart','muscle'):inter(D1,P,t,'mis','I1 CpG strat')
inter(D1[~D1.s],P,'brain','mis','I1 nonCpG only');inter(D1[D1.s],P,'brain','mis','I1 CpG only')


# ---- next cell ----

import json,itertools,time
SP='Macaca_mulatta Callithrix_jacchus Mus_musculus Rattus_norvegicus Oryctolagus_cuniculus Bos_taurus Canis_lupus_familiaris Equus_caballus Loxodonta_africana'.split()
def best(ex,txs):
    L_=len(ex);e=np.frombuffer(ex.encode(),'u1');b=(0,None)
    for s in txs:
        if len(s)<L_:continue
        a=np.lib.stride_tricks.sliding_window_view(np.frombuffer(s.encode(),'u1'),L_);m=(a==e).mean(1);k=int(m.argmax())
        if m[k]>b[0]:b=(float(m[k]),s[k:k+L_])
    return b
idt=lambda a,b:sum(x==y for x,y in zip(a,b))/len(a) if len(a)==len(b) else 0
def sites(c):
    s=0.
    for w in range(3):
        alts=[cod[c[:w]+b+c[w+1:]] for b in 'ACGT' if b!=c[w]];s+=sum(x==cod[c] for x in alts)/3
    return s
sc={c:sites(c) for c in cod};dcache={}
def diffs(a,b):
    if (a,b) in dcache:return dcache[(a,b)]
    d=[w for w in range(3) if a[w]!=b[w]];S_=N_=0.;n=0
    for p in itertools.permutations(d):
        c=a;s=0;ns_=0;bad=False
        for w in p:
            c2=c[:w]+b[w]+c[w+1:]
            if cod[c2]=='*' and c2!=b:bad=True;break
            s+=cod[c2]==cod[c];ns_+=cod[c2]!=cod[c];c=c2
        if not bad:S_+=s;N_+=ns_;n+=1
    r=(S_/n,N_/n) if n else (0,0);dcache[(a,b)]=r;return r
t0=time.time();rec=[];ORT={}
J={s:{} for s in SP}
for s in SP:
    for k,q in json.load(open(f'/tmp/orth/{s}.json')).items():J[s].setdefault(k.split('|')[0],set()).add(q)
used=P[P.i.isin(EX)&P.j.isin(EX)];print('pairs with seq',len(used))
for q,r in used.iterrows():
    (ea,oa),(eb,ob)=EX[r.i],EX[r.j]
    for s in SP:
        tx=J[s].get(r.g.upper(),())
        if not tx:continue
        (ma,wa),(mb,wb)=best(ea,tx),best(eb,tx)
        if ma<.6 or mb<.6 or wa==wb:continue
        # each window must be closer to its own twin
        if len(ea)==len(eb) and (idt(wa,eb)>=ma or idt(wb,ea)>=mb):continue
        if ea.count('N')+eb.count('N'):continue
        for side,ex,o,w in(('x',ea,oa,wa),('y',eb,ob,wb)):
            Sd=Nd=Ss=Ns=0.;aa=[]
            for k in range(o,len(ex)-2,3):
                a,b=ex[k:k+3],w[k:k+3]
                if cod.get(a,'*')=='*' or cod.get(b,'*')=='*':aa.append(None);continue
                m=(sc[a]+sc[b])/2;Ss+=m;Ns+=3-m;x=diffs(a,b);Sd+=x[0];Nd+=x[1];aa.append(cod[a]==cod[b])
            rec.append((q,s,side,Sd,Nd,Ss,Ns));ORT[(q,s,side)]=aa
R=pd.DataFrame(rec,columns='q s side Sd Nd Ss Ns'.split());print(round(time.time()-t0),'s',R.groupby('s').q.nunique().to_dict());
U=R.groupby(['q','side'])[['Sd','Nd','Ss','Ns']].sum().unstack();print('pairs',len(U),'species per pair',R.groupby('q').s.nunique().describe().to_dict())
R.to_csv('/tmp/orth/R.csv',index=False)


# ---- next cell ----

U=U.fillna(0)
def oD(U,sel=None):
    out=[]
    for q,r in U.iterrows():
        for c,d,s in(('N','Nd','Ns'),('S','Sd','Ss')):
            a,b=r[(d,'x')],r[(d,'y')]
            if a+b>0 and r[(s,'x')]>0 and r[(s,'y')]>0:out.append((q,c,False,a,b,np.log(r[(s,'x')]/r[(s,'y')])))
    return pd.DataFrame(out,columns='q c s ox oy off'.split())
tot=R[['Sd','Nd','Ss','Ns']].sum();print('dN/dS pooled',(tot.Nd/tot.Ns)/(tot.Sd/tot.Ss),tot.to_dict())
D2=oD(U)
for t in('brain','vbrain','heart','muscle'):inter(D2,P,t,'N','I2 dN/dS',1000)
full9=R.groupby('q').s.nunique();U8=U[U.index.map(full9)>=8];inter(oD(U8),P,'brain','N','I2 >=8 species',1000)
loe=A.loeuf
P['loeuf']=P.i.map(loe);keep=set(P.index[P.loeuf<.6]);inter(D2[D2.q.isin(keep)],P,'brain','N','I2 LOEUF<.6',1000)
# I4 conserved vs variable residues
cons={}
for q in U.index:
    for side,ii in(('x',P.i[q]),('y',P.j[q])):
        L_=[ORT[(q,s,side)] for s in SP if (q,s,side) in ORT]
        if len(L_)<5:continue
        for j in range(len(L_[0])):cons[(q,side,j)]=all(z[j] is not False for z in L_)
out=[];YM=Y[Y.cls=='mis'];gi_={i:d for i,d in YM.groupby('i')}
for q,r in P.iterrows():
    a,b=gi_.get(r.i),gi_.get(r.j)
    if a is None or b is None or (q,'x',0) not in cons:continue
    ca=a.j.map(lambda j:cons.get((q,'x',j)));cb=b.j.map(lambda j:cons.get((q,'y',j)))
    for c,v_ in(('cons',True),('var',False)):
        x1,y1=a[ca==v_],b[cb==v_]
        if len(x1) and len(y1) and x1.obs.sum()+y1.obs.sum()>0:out.append((q,c,False,x1.obs.sum(),y1.obs.sum(),np.log(x1.e.sum()/y1.e.sum())))
D4=pd.DataFrame(out,columns='q c s ox oy off'.split());print('share conserved residues',np.mean([v for v in cons.values()]),D4.groupby('c')[['ox','oy']].sum().to_dict())
for t in('brain','vbrain'):inter(D4,P,t,'cons','I4',1000)
r_=P.dropna(subset=['brain']);uu=U.loc[U.index.isin(r_.index)]
P['dnds_x']=[(U.loc[q,('Nd','x')]/U.loc[q,('Ns','x')])/max(U.loc[q,('Sd','x')]/U.loc[q,('Ss','x')],1e-9) if q in U.index else np.nan for q in P.index]
P['dnds_y']=[(U.loc[q,('Nd','y')]/U.loc[q,('Ns','y')])/max(U.loc[q,('Sd','y')]/U.loc[q,('Ss','y')],1e-9) if q in U.index else np.nan for q in P.index]


# ---- next cell ----

def ptest(D,t):
    x=2*P[t].values-1;D=D[np.isfinite(x[D.q.values])];X0=x[D.q.values];Z=(D.c=='N').values*1.;X=np.c_[X0*(1-Z),X0*Z];n=(D.ox+D.oy).values;b=np.zeros(2)
    for _ in range(25):
        q=expit(D.off.values+X@b);b+=np.clip(np.linalg.solve(X.T@((n*q*(1-q))[:,None]*X)+1e-9*np.eye(2),X.T@(D.ox.values-n*q)),-2,2)
    return np.exp(b[1]-b[0])
gq=P.g.values;gs=set(gq[D2.q]);l=sorted((round(ptest(D2[gq[D2.q]!=g],'brain'),3),g) for g in gs);print('LOO',l[:3],l[-4:])
drop=[g for _,g in l[-3:]];inter(D2[~pd.Series(gq[D2.q],index=D2.index).isin(drop)],P,'brain','N','I2 minus 3 most influential '+','.join(drop),1000)
mx=P[['dnds_x','dnds_y']].max(axis=1);inter(D2[D2.q.isin(set(P.index[mx<.5]))],P,'brain','N','I2 both dN/dS<.5',1000)
# pair-level: is the more used twin the slower one?
from scipy.stats import binomtest,spearmanr
for t in('brain','vbrain','heart','muscle'):
    z=P[(P[t]-.5).abs()>.2].dropna(subset=['dnds_x','dnds_y',t]);z=z[z.dnds_x!=z.dnds_y];k=((z[t]>.5)==(z.dnds_x<z.dnds_y)).sum();print(t,'used twin slower',k,len(z),'p=%.3g'%binomtest(int(k),len(z)).pvalue)
def joint(D,t1,t2,c,B=1000):
    d=D[D.c==c];X=2*P[[t1,t2]].values-1;d=d[np.isfinite(X[d.q.values]).all(1)];X=X[d.q.values];n=(d.ox+d.oy).values;ox=d.ox.values;off=d.off.values;gi=pd.factorize(gq[d.q])[0];K=gi.max()+1;rg=np.random.default_rng(1)
    def f(w):
        b=np.zeros(2)
        for _ in range(25):
            q=expit(off+X@b);b+=np.clip(np.linalg.solve(X.T@((w*n*q*(1-q))[:,None]*X)+1e-6*np.eye(2),X.T@(w*(ox-n*q))),-2,2)
        return b
    b=f(np.ones(len(d)));bs=np.array([f(np.bincount(rg.integers(0,K,K),minlength=K)[gi]*1.) for _ in range(B)]);q=lambda v:'%.2f-%.2f'%tuple(np.exp(np.percentile(v,[2.5,97.5])))
    print('joint',c,t1,t2,len(d),np.exp(b).round(2),q(bs[:,0]),q(bs[:,1]),'ratio %.2f'%np.exp(b[0]-b[1]),q(bs[:,0]-bs[:,1]))
joint(D2,'brain','heart','N');joint(D2,'brain','muscle','N')
# outside MANE vs MANE confounding
o=P[['g','A','B','brain','vbrain','heart','muscle','loeuf','misox','misex','misoy','misey','synox','synex','synoy','syney','dnds_x','dnds_y']].copy();o['n_species']=o.index.map(full9)
for s in 'xy':
    for d in('Sd','Nd','Ss','Ns'):o[f'{d}_{s}']=[U.loc[q,(d,s)] if q in U.index else np.nan for q in o.index]
o.to_csv('PROJECT/case-search/tables/conservation_by_pair.csv',index=False)
print(P.loc[P.g.isin(['PHKB','CAMK2D','CACNB1']),['g','brain','muscle','dnds_x','dnds_y']]);print(P.assign(m=mx).nlargest(8,'m')[['g','brain','dnds_x','dnds_y']])


# ---- next cell (phyloP, scores fetched with bigwig_scores.py) ----

SCO={k:json.load(open(f'/tmp/orth/{k}.json')) for k in('phyloP100way','phastCons100way','phyloP470way')}
def expos(i,key,sc):
    ex,o=EX[i];vv=sc[key];vv=vv if A.loc[i].st=='+' else vv[::-1];n=len(ex);assert len(vv)==n
    k=np.arange(1,n-3);w=(k-o)%3;v_=np.array(vv,float)[1:n-3];return v_[w<2].mean(),v_[w==2].mean()
for n_,sc_ in SCO.items():
    for s,ii,co in(('x','i','A'),('y','j','B')):
        z=[expos(i,k,sc_) for i,k in zip(P[ii],P[co])];P[f'{n_}_12_{s}'],P[f'{n_}_3_{s}']=zip(*z)
def slope(t,c,B=2000,mask=None):
    d=P[P[t].notna()] if mask is None else P[P[t].notna()&mask];x=(2*d[t]-1).values;y=(d[c+'_x']-d[c+'_y']).values;gi=pd.factorize(d.g)[0];K=gi.max()+1;rg=np.random.default_rng(1);f=lambda w:(w*x*y).sum()/(w*x*x).sum()
    bs=[f(np.bincount(rg.integers(0,K,K),minlength=K)[gi]) for _ in range(B)];return '%.3f (%.3f to %.3f) n=%d'%(f(np.ones(len(d))),*np.percentile(bs,[2.5,97.5]),len(d))
print(P[[c for c in P if 'way_' in c]].mean().round(2).to_dict())
for n_ in SCO:
    for t in('brain','vbrain','heart','muscle'):print(n_,t,'codon1-2',slope(t,n_+'_12'),'| codon3',slope(t,n_+'_3'))
print('LOEUF<.6',slope('brain','phyloP100way_12',mask=P.loeuf<.6))
for t in('brain','vbrain','heart','muscle'):
    z=P[(P[t]-.5).abs()>.2];k=((z[t]>.5)==(z.phyloP100way_12_x>z.phyloP100way_12_y)).sum();print(t,'used twin more conserved',k,len(z),'p=%.3g'%binomtest(int(k),len(z)).pvalue)
gq2=P.g.values
def sl(m):
    d=P[P.brain.notna()&m];x=2*d.brain-1;return ((d.phyloP100way_12_x-d.phyloP100way_12_y)*x).sum()/(x*x).sum()
l=sorted((round(sl(P.g!=g),3),g) for g in P.g.unique());print('LOO',l[:2],l[-2:])
# brain with heart/muscle jointly
for t2 in('heart','muscle'):
    d=P.dropna(subset=['brain',t2]);X=2*d[['brain',t2]].values-1;y=(d.phyloP100way_12_x-d.phyloP100way_12_y).values;gi=pd.factorize(d.g)[0];K=gi.max()+1;rg=np.random.default_rng(1);bs=[]
    F=lambda w:np.linalg.solve(X.T@(w[:,None]*X),X.T@(w*y))
    for _ in range(2000):bs.append(F(np.bincount(rg.integers(0,K,K),minlength=K)[gi]*1.))
    bs=np.array(bs);print('joint brain,',t2,len(d),F(np.ones(len(d))).round(2),np.percentile(bs,[2.5,97.5],axis=0).round(2).tolist(),'diff',np.percentile(bs[:,0]-bs[:,1],[2.5,97.5]).round(2))
# exploratory: human missense at phyloP>=2 vs <2
out=[]
def ph_at(i,key):
    ex,o=EX[i];v_=SCO['phyloP100way'][key];v_=v_ if A.loc[i].st=='+' else v_[::-1];return [np.mean(v_[max(0,o+3*j):o+3*j+2]) for j in range((len(ex)-o)//3+1) if o+3*j+2<=len(ex)]
for q,r in P.iterrows():
    a,b=gi_.get(r.i),gi_.get(r.j)
    if a is None or b is None:continue
    pa,pb=ph_at(r.i,r.A),ph_at(r.j,r.B);ca=a.j.map(lambda j:pa[j]>=2);cb=b.j.map(lambda j:pb[j]>=2)
    for c,v_ in(('hi',True),('lo',False)):
        x1,y1=a[ca==v_],b[cb==v_]
        if len(x1) and len(y1) and x1.obs.sum()+y1.obs.sum()>0:out.append((q,c,False,x1.obs.sum(),y1.obs.sum(),np.log(x1.e.sum()/y1.e.sum())))
D5=pd.DataFrame(out,columns='q c s ox oy off'.split());print(D5.groupby('c')[['ox','oy']].sum().sum(axis=1).to_dict());inter(D5,P,'brain','hi','expl phyloP>=2',1000)
ot=pd.read_csv('PROJECT/case-search/tables/conservation_by_pair.csv')
for c in P:
    if 'way_' in c:ot[c]=P[c].values
ot.to_csv('PROJECT/case-search/tables/conservation_by_pair.csv',index=False)
