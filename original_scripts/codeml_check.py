# Cells of the codeml analysis (Rule 13 in Table S6). Need PAML and the intermediate files in /tmp/cs and /tmp/orth.
# The codeml() trial at the end of the first cell gave no values (format error in the control file). The calculation is done by one() in the second cell.

import pandas as pd,numpy as np,pickle,json,os,subprocess,re,collections,time,shutil,tempfile,itertools
from concurrent.futures import ThreadPoolExecutor
B='PROJECT/case-search/tables/'
P=pd.read_csv(B+'conservation_by_pair.csv')
src=open('/tmp/cs/homolog.py').read().split('import difflib')[0].replace(',pysam','');ns={};exec(src,ns)
A,MX2,XS,ph,cod,rc=[ns[k] for k in('A','MX2','XS','ph','cod','rc')]
key={(f'{r.ch}:{r.x0}-{r.x1}',f'{r.ch}:{r.y0}-{r.y1}'):(r.i,r.j) for r in MX2.itertuples()}
P['i'],P['j']=zip(*[key[(a,b)] for a,b in zip(P.A,P.B)])
def exo(i):
    a=A.loc[i];s=XS[i];fw=s if a.st=='+' else rc(s);n=int(a.e-a.s+1);return fw[3:3+n],(3-ph[i].most_common(1)[0][0])%3
SP='Macaca_mulatta Callithrix_jacchus Mus_musculus Rattus_norvegicus Oryctolagus_cuniculus Bos_taurus Canis_lupus_familiaris Equus_caballus Loxodonta_africana'.split()
def best(ex,txs):
    L_=len(ex);e=np.frombuffer(ex.encode(),'u1');b=(0,None)
    for s in txs:
        if len(s)<L_:continue
        a=np.lib.stride_tricks.sliding_window_view(np.frombuffer(s.encode(),'u1'),L_);m=(a==e).mean(1);k=int(m.argmax())
        if m[k]>b[0]:b=(float(m[k]),s[k:k+L_])
    return b
idt=lambda a,b:sum(x==y for x,y in zip(a,b))/len(a) if len(a)==len(b) else 0
J={s:{} for s in SP}
for s in SP:
    for k,q in json.load(open(f'/tmp/orth/{s}.json')).items():J[s].setdefault(k.split('|')[0],set()).add(q)
AL={}
for q,r in P.iterrows():
    (ea,oa),(eb,ob)=exo(r.i),exo(r.j);z={'x':{'human':ea[oa:]},'y':{'human':eb[ob:]}}
    for s in SP:
        tx=J[s].get(r.g.upper(),())
        if not tx:continue
        (ma,wa),(mb,wb)=best(ea,tx),best(eb,tx)
        if ma<.6 or mb<.6 or wa==wb:continue
        if len(ea)==len(eb) and (idt(wa,eb)>=ma or idt(wb,ea)>=mb):continue
        z['x'][s]=wa[oa:];z['y'][s]=wb[ob:]
    AL[q]={d:{s:[(c if cod.get(c,'*')!='*' else '---') for c in(v[k:k+3] for k in range(0,len(v)-2,3))] for s,v in z[d].items()} for d in 'xy'}
nsp=pd.Series({q:len(AL[q]['x'])-1 for q in AL});print('pairs',len(P),'species match stored',(nsp==P.n_species.fillna(0)).all(),'<3 species:',P.g[nsp<3].tolist(),nsp.value_counts().to_dict())
pickle.dump(AL,open('/tmp/orth/AL.pkl','wb'))
T1=((('human','Macaca_mulatta'),'Callithrix_jacchus'),(('Mus_musculus','Rattus_norvegicus'),'Oryctolagus_cuniculus')),('Bos_taurus',('Canis_lupus_familiaris','Equus_caballus')),'Loxodonta_africana'
T2=T1[0],(('Bos_taurus','Equus_caballus'),'Canis_lupus_familiaris'),T1[2]
def prune(t,k):
    if isinstance(t,str):return t if t in k else None
    c=[x for x in(prune(u,k) for u in t) if x];return None if not c else c[0] if len(c)==1 else tuple(c)
def nwk(t):return t if isinstance(t,str) else '('+','.join(map(nwk,t))+')'
def unroot(t):
    if len(t)==2:
        a,b=t;t=(*a,b) if not isinstance(a,str) else (a,*b)
    return t
ab=lambda s:s[:3]+s.split('_')[-1][:5] if s!='human' else s
def codeml(al,tree=T1,cf=2,w0=(.1,1.)):
    keep=[s for s in al if any(c!='---' for c in al[s])];tr=nwk(unroot(prune(tree,set(keep))));n=len(next(iter(al.values())))
    for s in keep:tr=re.sub(rf'\b{s}\b',ab(s),tr)
    out=None
    for w in w0:
        d=tempfile.mkdtemp(dir='/tmp')
        try:
            open(d+'/s.phy','w').write(f'{len(keep)} {3*n}\n'+''.join(f'{ab(s)}  {"".join(al[s])}\n' for s in keep));open(d+'/t.nwk','w').write(tr+';\n')
            open(d+'/c.ctl','w').write(f'seqfile=s.phy\ntreefile=t.nwk\noutfile=o\nnoisy=0\nverbose=0\nrunmode=0\nseqtype=1\nCodonFreq={cf}\nclock=0\nmodel=0\nNSsites=0\nicode=0\nfix_kappa=0\nkappa=2\nfix_omega=0\nomega={w}\ngetSE=0\nRateAncestor=0\nSmall_Diff=.5e-6\ncleandata=0\nmethod=0\n')
            try:r=subprocess.run(['codeml','c.ctl'],cwd=d,stdin=subprocess.DEVNULL,capture_output=True,text=True,timeout=300)
            except subprocess.TimeoutExpired:continue
            o=open(d+'/o').read() if os.path.exists(d+'/o') else ''
            m=re.search(r'lnL.*?:\s*(-?[\d.]+)',o);br=re.findall(r'^\s+\d+\.\.\d+\s+([\d.\-nae ]+)$',o,re.M);br=[list(map(float,b.split())) for b in br if len(b.split())==8]
            if not m or not br:
                if out is None:err=(r.stdout+r.stderr)[-300:]
                continue
            b=np.array(br);x=dict(lnL=float(m[1]),w=float(re.search(r'omega \(dN/dS\)\s*=\s*([\d.]+)',o)[1]),k=float(re.search(r'kappa \(ts/tv\)\s*=\s*([\d.]+)',o)[1]),N=b[0,1],S=b[0,2],Nd=b[:,6].sum(),Sd=b[:,7].sum(),dS=b[:,5].sum(),nsp=len(keep),cod=n)
            if out is None or x['lnL']>out['lnL']:out=x
        finally:shutil.rmtree(d,ignore_errors=True)
    return out or dict(err=err if 'err' in locals() else 'timeout')
t=time.time()
for q in list(nsp[nsp>=8].index[:3]):print(P.g[q],codeml(AL[q]['x']),codeml(AL[q]['y']),'NG',P.loc[q,['Nd_x','Sd_x','Nd_y','Sd_y']].tolist())
print(time.time()-t)


# ---- next cell ----

_r=subprocess.run;subprocess_=subprocess

import scipy.optimize
from scipy.special import expit
def one(al,tree=T1,cf=2,w=.2,k=None,tmo=600):
    keep=[s for s in al if any(c!='---' for c in al[s])];tr=nwk(unroot(prune(tree,set(keep))));n=len(next(iter(al.values())))
    for s in keep:tr=re.sub(rf'\b{s}\b',ab(s),tr)
    d=tempfile.mkdtemp(dir='/tmp')
    try:
        open(d+'/s.phy','w').write(f'{len(keep)} {3*n}\n'+''.join(f'{ab(s)}  {"".join(al[s])}\n' for s in keep));open(d+'/t.nwk','w').write(tr+';\n')
        c=dict(seqfile='s.phy',treefile='t.nwk',outfile='o',noisy=0,verbose=0,runmode=0,seqtype=1,CodonFreq=cf,clock=0,model=0,NSsites=0,icode=0,fix_kappa=int(k is not None),kappa=k or 2,fix_omega=0,omega=w,getSE=0,RateAncestor=0,Small_Diff='.5e-6',cleandata=0,method=0)
        open(d+'/c.ctl','w').write('\n'.join(f'{a} = {b}' for a,b in c.items())+'\n')
        try:r=_r(['codeml','c.ctl'],cwd=d,stdin=subprocess_.DEVNULL,capture_output=True,text=True,timeout=tmo)
        except subprocess_.TimeoutExpired:return dict(err='timeout')
        o=open(d+'/o').read() if os.path.exists(d+'/o') else ''
        m=re.search(r'lnL\(ntime:.*?\):\s*(-?[\d.]+)',o);o2=o.split('dN & dS for each branch')[-1]
        br=[]
        for l in o2.split('\n'):
            t_=l.split()
            if len(t_)==9 and '..' in t_[0]:
                try:br.append(list(map(float,t_[1:])))
                except ValueError:pass
        if not m or not br:return dict(err=(r.stdout+r.stderr)[-200:])
        b=np.array(br);kk=re.search(r'kappa \(ts/tv\)\s*=\s*([\d.]+)',o)
        return dict(lnL=float(m[1]),w=float(re.search(r'omega \(dN/dS\)\s*=\s*([\d.]+)',o)[1]),k=float(kk[1]) if kk else k,N=b[0,1],S=b[0,2],Nd=b[:,6].sum(),Sd=b[:,7].sum(),dS=b[:,5].sum(),nsp=len(keep),cod=n)
    finally:shutil.rmtree(d,ignore_errors=True)
def two(al,**a):
    z=[one(al,w=w,**a) for w in(.1,1.)];g=[x for x in z if 'lnL' in x];return max(g,key=lambda x:x['lnL']) if g else z[0]
t=time.time();qs=[q for q in AL if nsp[q]>=3]
def runall(v,f):
    with ThreadPoolExecutor(4) as ex:o=list(ex.map(lambda z:dict(q=z[0],d=z[1],v=v,g=P.g[z[0]],**f(AL[z[0]][z[1]])),[(q,d) for q in qs for d in 'xy']))
    print(v,'done',round(time.time()-t),flush=True);return pd.DataFrame(o)
R=[runall('main',two)];km=float(R[0].k.median());print('median kappa',km)
R+=[runall('F1x4',lambda a:one(a,cf=1)),runall('tree2',lambda a:one(a,tree=T2)),runall('kfix',lambda a:one(a,k=km))]
R=pd.concat(R,ignore_index=True);R.to_csv('/tmp/orth/codeml.csv',index=False)
if 'err' in R:print(R[R.lnL.isna()][['g','d','v','err']].to_string()[:1500])
print(R[R.v=='main'][['w','k','dS','Nd','Sd','N','S','cod']].describe().round(3).to_string())
def data(v,dsmax=10):
    out=[];bad=[]
    for q,z in R[R.v==v].groupby('q'):
        z=z.set_index('d')
        if z.lnL.isna().any() or z.dS.max()>dsmax:bad.append(P.g[q]);continue
        for c in 'NS':
            a,b=z[c+'d']['x'],z[c+'d']['y']
            if a+b>1e-3:out.append((q,c,a,b,np.log(z[c]['x']/z[c]['y'])))
    return pd.DataFrame(out,columns='q c ox oy off'.split()),bad
def inter(D,t,lab,B=1000):
    x=2*P[t]-1;D=D[D.q.map(x).notna()];X0=D.q.map(x).values;Z=(D.c=='N').values*1.;X=np.c_[X0*(1-Z),X0*Z];n=(D.ox+D.oy).values;ox=D.ox.values;off=D.off.values
    gi=pd.factorize(D.q.map(P.g))[0];K=gi.max()+1;rg=np.random.default_rng(1)
    def f(w):
        b=np.zeros(2)
        for _ in range(25):
            p=expit(off+X@b);b+=np.clip(np.linalg.solve(X.T@((w*n*p*(1-p))[:,None]*X)+1e-9*np.eye(2),X.T@(w*(ox-n*p))),-2,2)
        return b
    b=f(np.ones(len(D)));bs=np.array([f(np.bincount(rg.integers(0,K,K),minlength=K)[gi]*1.) for _ in range(B)]);c=lambda v:'%.2f-%.2f'%tuple(np.exp(np.percentile(v,[2.5,97.5])));e=bs[:,1]-bs[:,0]
    print(f'{lab} [{t}] pairs {D.q.nunique()} genes {K} | N {np.exp(b[1]):.2f} ({c(bs[:,1])}) | S {np.exp(b[0]):.2f} ({c(bs[:,0])}) | ratio {np.exp(b[1]-b[0]):.2f} ({c(e)}) p={2*min((e>0).mean(),(e<0).mean()):.3f}',flush=True)
D,bad=data('main');print('dropped',bad)
for t_ in('brain','vbrain','heart','muscle'):inter(D,t_,'MAIN')
for v in('F1x4','tree2','kfix'):
    d,b=data(v);print(v,'dropped',b);inter(d,'brain',v)
inter(data('main',1e9)[0],'brain','no dS filter')
inter(D[~D.q.map(P.g).isin(['RPE','FGFR3','PFKP'])],'brain','minus 3');inter(D[D.q.map(nsp)>=5],'brain','>=5 sp')
# joined exons
good=set(D.q);U=[q for q in qs if q in good and P.brain[q]==P.brain[q] and (P.brain[q]>=.7 or P.brain[q]<=.3)]
def cat(L,used):
    o={s:[] for s in ['human']+SP}
    for q in L:
        a=AL[q]['x' if (P.brain[q]>=.7)==used else 'y'];n=len(a['human'])
        for s in o:o[s]+=a.get(s,['---']*n)
    return o
t1=time.time()
with ThreadPoolExecutor(2) as ex:C=list(ex.map(lambda u:one(cat(U,u)),(True,False)))
print('joined',len(U),'genes',P.g[U].nunique(),'used',C[0],'\nminor',C[1],'s',round(time.time()-t1,1))


# ---- next cell ----


W=R[R.v=='main'].set_index(['q','d']);rows=[]
for q in U:
    u,m=('x','y') if P.brain[q]>=.7 else ('y','x');r=dict(q=q,g=P.g[q],b=round(P.brain[q],3),nsp=nsp[q])
    for t_,d in(('u',u),('m',m)):
        z=W.loc[(q,d)];r.update({t_+'Nd':z.Nd,t_+'Sd':z.Sd,t_+'N':z.N,t_+'S':z.S,t_+'w':z.w,t_+'cod':z['cod'],t_+'ngN':P.loc[q,'Nd_'+d],t_+'ngS':P.loc[q,'Sd_'+d],t_+'ngNs':P.loc[q,'Ns_'+d],t_+'ngSs':P.loc[q,'Ss_'+d]})
    rows.append(r)
Q=pd.DataFrame(rows);s=Q.select_dtypes('number').sum()
om=lambda n,N,sd,S:(n/N)/(sd/S)
print('codeml sums used',om(s.uNd,s.uN,s.uSd,s.uS),'minor',om(s.mNd,s.mN,s.mSd,s.mS),s[['uNd','uSd','mNd','mSd']].round(0).to_dict())
print('NG sums used',om(s.ungN,s.ungNs,s.ungS,s.ungSs),'minor',om(s.mngN,s.mngNs,s.mngS,s.mngSs),s[['ungN','ungS','mngN','mngS']].round(0).to_dict())
Q['diff']=Q.uNd-Q.mNd;print(Q.sort_values('diff')[['g','b','nsp','ucod','mcod','uNd','uSd','mNd','mSd','ungN','ungS','mngN','mngS']].round(2).iloc[list(range(12))+list(range(-12,0))].to_string())
inter(D[D.q.isin(U)],'brain','clear pairs only')
inter(D[D.q.isin(P.index[P.brain.between(.3,.7)])],'brain','middle pairs')
from scipy.stats import binomtest
a=(Q.uw<Q.mw).sum();b=(Q.uw>Q.mw).sum();print('used slower',a,'faster',b,'tie',len(Q)-a-b,binomtest(int(a),int(a+b)).pvalue)


# ---- next cell ----


def ratio_boot(Q,B=2000):
    g=pd.factorize(Q.g)[0];K=g.max()+1;rg=np.random.default_rng(1);V=Q[['uNd','uN','uSd','uS','mNd','mN','mSd','mS']].values
    f=lambda w:(lambda s:om(*s[:4])/om(*s[4:]))((V*w[:,None]).sum(0))
    b=[f(np.bincount(rg.integers(0,K,K),minlength=K)[g]*1.) for _ in range(B)];return '%.2f (%.2f-%.2f) n=%d'%(f(np.ones(len(Q))),*np.percentile(b,[2.5,97.5]),len(Q))
Q['lr']=Q[['ucod','mcod']].min(axis=1)/Q[['ucod','mcod']].max(axis=1);print(Q[Q.lr<.5][['g','ucod','mcod','uNd','mNd']].to_string())
QM=Q[Q.lr>=.5];print('sum ratio all',ratio_boot(Q),'| matched length',ratio_boot(QM),'| matched minus PFKP',ratio_boot(QM[QM.g!='PFKP']))
UM=QM.q.tolist();U2=[q for q in UM if P.g[q]!='PFKP']
with ThreadPoolExecutor(4) as ex:C2=list(ex.map(lambda a:one(cat(*a)),[(UM,True),(UM,False),(U2,True),(U2,False)]))
for l,(a,b) in(('matched',C2[:2]),('matched-PFKP',C2[2:])):print(l,'omega used',a['w'],'minor',b['w'],'ratio',round(a['w']/b['w'],3))
lr=P.index.map(lambda q:min(len(AL[q]['x']['human']),len(AL[q]['y']['human']))/max(len(AL[q]['x']['human']),len(AL[q]['y']['human'])));P['lr']=lr
inter(D[D.q.map(P.lr)>=.5],'brain','per-pair, matched length');inter(D[~D.q.map(P.g).isin(['PFKP'])],'brain','per-pair minus PFKP')
wide=R.pivot(index='q',columns=['v','d'],values=['w','k','Nd','Sd','N','S','dS']);wide.columns=['_'.join(c) for c in wide.columns];o=P[['g','A','B','brain','vbrain','heart','muscle']].join(wide);o.insert(3,'n_species',nsp);o.to_csv('/tmp/orth/codeml_by_pair.csv',index=False)

# The last table was saved as codeml_by_pair.csv.
