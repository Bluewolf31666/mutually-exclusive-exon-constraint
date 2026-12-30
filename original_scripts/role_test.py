import pickle,numpy as np,pandas as pd,statsmodels.api as sm,re
A,MX2,GU,GP,PS,REL=pd.read_pickle('/tmp/cs/roles.pkl');T0=pd.read_pickle('/tmp/cs/TT.pkl')
V=pickle.load(open('/tmp/cs/V.pkl','rb'))[0]+pickle.load(open('/tmp/cs/V2.pkl','rb'))[0];SEQ={**pickle.load(open('/tmp/cs/SEQ.pkl','rb')),**pickle.load(open('/tmp/cs/SEQ2.pkl','rb'))}
T=A.loc[sorted(SEQ)]
# exon edges only: V holds exon +-30
AN=pd.Series([v[6] for v in V]).groupby(pd.Series([v[0] for v in V])).median()
ok={(v[0],v[1],v[3]):v[5] for v in V if v[4]=='PASS' and v[5]>0};cp=str.maketrans('ACGT','TGCA');rows=[]
for i,s,e in zip(T.index,T.s,T.e):
    if AN.get(i,0)<1e6:continue
    a5,a3=SEQ[i]        # a5 starts at s-32, a3 starts at e-2
    base=lambda p:(a5[p-(s-32)-1:p-(s-32)+2] if p<s else a3[p-(e-2)-1:p-(e-2)+2])
    for p,k in [(p,'ss') for p in(s-2,s-1,e+1,e+2)]+[(p,'in') for p in list(range(s-30,s-8))+list(range(e+9,e+31))]:
        t=base(p)
        if len(t)!=3 or 'N' in t:continue
        rv=t[1] in 'AG';tt=t[::-1].translate(cp) if rv else t
        for a in 'ACGT':
            if a!=t[1]:rows.append((i,k,tt+'>'+(a.translate(cp) if rv else a),ok.get((i,p,a),0)>0))
X=pd.DataFrame(rows,columns='i k mt obs'.split());r=X[(X.k=='in')&~X.i.map(A.role).eq('x')].groupby('mt').obs.mean();X['e']=X.mt.map(r);g=X.groupby(['k','i'])[['obs','e']].sum()
D=T.copy()
for k,m in(('ss','ss'),('in','int')):
    z=g.loc[k].reindex(D.index);D[m+'_obs']=z.obs.astype(float);D[m+'_e']=z.e
D=D[D.ss_e.notna()&D.loeuf.notna()]
# sanity against stored values
o=pd.read_csv('PROJECT/disease-tissue/main_9970_exons.csv').merge(D,left_on=['chrom','start','end'],right_on=['ch','s','e']);print('check stored',len(o),(o.splice_variants_observed==o.ss_obs).mean(),(o.ss_e/o.splice_variants_expected).median())
D.to_pickle('/tmp/cs/D.pkl')
def fit(d,xs,o='ss'):
    Z=sm.add_constant(d[xs].astype(float));m=sm.GLM(d[o+'_obs'],Z,family=sm.families.Poisson(),offset=np.log(d[o+'_e'])).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(d.g)[0]});c=m.conf_int().loc[xs[0]];return f'{np.exp(m.params[xs[0]]):.2f} ({np.exp(c[0]):.2f}-{np.exp(c[1]):.2f}) p={m.pvalues[xs[0]]:.2g}'
D['out']=(D.kind=='out')*1.;D['swap']=(D.role=='swap')*1.;D['m3']=(D.L%3==0)*1.
L=D[D.med<.9]
print(D.assign(b=np.where(D.med<.9,'low','high')).groupby(['b','role','kind']).agg(n=('ss_obs','size'),obs=('ss_obs','sum'),e=('ss_e','sum'),io=('int_obs','sum'),ie=('int_e','sum'),loeuf=('loeuf','median'),med=('med','median')).assign(r=lambda z:z.obs/z.e,ri=lambda z:z.io/z.ie).round(2).to_string())
c=['loeuf','med','out']
print('PRIMARY swap vs other low-use',fit(L,['swap']+c),'n',len(L),int(L.swap.sum()))
print('vs cassette3',fit(L[L.role!='cassetteX'],['swap']+c));print('vs cassetteX',fit(L[L.role!='cassette3'],['swap']+c))
print('MANE only',fit(L[L.out==0],['swap','loeuf','med']));print('outside only',fit(L[L.out==1],['swap','loeuf','med']))
q=D[(D.role=='always')|((D.role=='swap')&(D.med<.9))];print('swap low vs always',fit(q,['swap','loeuf']));q=D[(D.role=='always')|((D.role=='swap')&(D.med<.5))];print('swap <50% vs always',fit(q,['swap','loeuf']),int(q.swap.sum()))
q=D[(D.role=='always')|(D.role.str.startswith('cass'))].assign(c=lambda z:z.role.str.startswith('cass')*1.);print('cassette vs always',fit(q,['c','loeuf']))
print('intron control',fit(L,['swap']+c,'int'));ch=L.g.str.match(r'^(SCN|CACNA|GRI|GLRA)');print('without channels/receptors',fit(L[~ch],['swap']+c),int(L[~ch].swap.sum()))
s=L[L.swap==1];print('length of swap',s.L.describe()[['25%','50%','75%']].tolist(),'max use',s.umax.describe().round(2).to_dict())
L2=L.assign(hi=(L.umax>=.9)*1.);print('adj top-tissue use',fit(L2.dropna(subset=['umax']),['swap','loeuf','med','out','umax','m3']))
for t in(.5,.7,.9):
    q=L[L.umax>=t];print('top tissue>=',t,fit(q,['swap']+c),int(q.swap.sum()))
