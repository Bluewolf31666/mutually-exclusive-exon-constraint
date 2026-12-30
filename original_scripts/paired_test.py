# Rules 4 and 5 in Table S6. Needs intermediate files made by the other scripts in this folder.
import pandas as pd,numpy as np
from scipy.special import expit
M5=pd.read_csv('../tables/paired_coding_variants.csv')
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
