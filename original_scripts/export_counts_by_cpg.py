"""Per pair: observed and expected gnomAD variants, split by CpG transition (I1) and by conserved / changed residue (I4).
Rebuilt from the local intermediate files in /tmp/cs and /tmp/orth (no download). Same rules as conservation_and_interaction.py."""
import pandas as pd,numpy as np,pickle,collections
T='PROJECT/case-search/tables/'
P=pd.read_csv(T+'conservation_by_pair.csv')
ns={};exec(open('/tmp/cs/homolog.py').read().split('import difflib')[0].replace(',pysam',''),ns)
A,MX2,XS,ph,cod,rc=[ns[k] for k in('A','MX2','XS','ph','cod','rc')]
n2={};exec(open('/tmp/cs/role_test.py').read().split('g=X.groupby')[0].replace('statsmodels.api as sm,re','re'),n2);rate=n2['r']
OV=pickle.load(open('/tmp/cs/ex_v.pkl','rb'))[0];ok={(x[0],x[1],x[3]) for x in OV if x[4]=='PASS' and x[5]>0}
key={(f'{r.ch}:{r.x0}-{r.x1}',f'{r.ch}:{r.y0}-{r.y1}'):(r.i,r.j) for r in MX2.itertuples()}
P['i'],P['j']=zip(*[key[(a,b)] for a,b in zip(P.A,P.B)])
rw=[]
for i in sorted(set(P.i)|set(P.j)):
    a=A.loc[i];s=XS[i];fw=s if a.st=='+' else rc(s);n=int(a.e-a.s+1);o=(3-ph[i].most_common(1)[0][0])%3;ex=fw[3:3+n]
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
AL=pickle.load(open('/tmp/orth/AL.pkl','rb'));cons={}
for q in AL:
    for d in 'xy':
        h=AL[q][d]['human'];O=[v for s,v in AL[q][d].items() if s!='human']
        if len(O)<5:continue
        for j,c in enumerate(h):cons[(q,d,j)]=all(c=='---' or v[j]=='---' or cod[v[j]]==cod[c] for v in O)
g=Y.groupby(['i','cls','cpg'])[['obs','e']].sum();by=dict(tuple(Y[Y.cls=='mis'].groupby('i')));O1=[];O2=[];cp=['brain','vbrain','heart','muscle']
z=lambda t:(int(t.obs.sum()),float(t.e.sum()))
for q,r in P.iterrows():
    base=dict(g=r.g,A=r.A,B=r.B);use={c:r[c] for c in cp}
    for c in('mis','syn'):
        for s in(True,False):
            v=[tuple(g.loc[(i,c,s)]) if (i,c,s) in g.index else (0,0.) for i in(r.i,r.j)];O1.append({**base,'cls':c,'cpg':s,'obs_A':int(v[0][0]),'exp_A':v[0][1],'obs_B':int(v[1][0]),'exp_B':v[1][1],**use})
    if (q,'x',0) in cons and r.i in by and r.j in by:
        a,b=by[r.i],by[r.j];ca=a.j.map(lambda j:cons.get((q,'x',j)));cb=b.j.map(lambda j:cons.get((q,'y',j)))
        for l,t in(('conserved',True),('changed',False)):
            x,y=z(a[ca==t]),z(b[cb==t]);O2.append({**base,'cls':'mis','residue':l,'obs_A':x[0],'exp_A':x[1],'obs_B':y[0],'exp_B':y[1],**use})
O1=pd.DataFrame(O1);O2=pd.DataFrame(O2);O1.to_csv(T+'paired_coding_variants_by_cpg.csv',index=False);O2.to_csv(T+'paired_missense_by_conserved_residue.csv',index=False)
s=O1.groupby(['A','B','cls'])[['obs_A','obs_B']].sum().unstack();p=P.set_index(['A','B']).loc[s.index]
print('totals equal stored',(s[('obs_A','mis')].values==p.misox.values).all(),(s[('obs_B','mis')].values==p.misoy.values).all(),(s[('obs_A','syn')].values==p.synox.values).all(),(s[('obs_B','syn')].values==p.synoy.values).all())
from scipy.special import expit
def fit(D,hi):
    D=D[D.brain.notna()&(D.exp_A>0)&(D.exp_B>0)&(D.obs_A+D.obs_B>0)];x=2*D.brain.values-1;Z=hi(D).values*1.;X=np.c_[x*(1-Z),x*Z];n=(D.obs_A+D.obs_B).values;off=np.log(D.exp_A/D.exp_B).values;b=np.zeros(2)
    for _ in range(25):
        q=expit(off+X@b);b+=np.linalg.solve(X.T@((n*q*(1-q))[:,None]*X),X.T@(D.obs_A.values-n*q))
    return np.exp([b[1],b[0],b[1]-b[0]]).round(2)
print('I1 mis,syn,ratio',fit(O1,lambda D:D.cls=='mis'),'I4 cons,changed,ratio',fit(O2,lambda D:D.residue=='conserved'),len(O1),len(O2))
