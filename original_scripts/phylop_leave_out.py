"""phyloP100way slope (more used minus less used twin) with influential genes left out. Input: tables/conservation_by_pair.csv"""
import pandas as pd,numpy as np
P=pd.read_csv('PROJECT/case-search/tables/conservation_by_pair.csv');T3=['PFKP','RPE','FGFR3']
def sl(P,t,c,B=2000):
    d=P[P[t].notna()];x=(2*d[t]-1).values;y=(d[c+'_x']-d[c+'_y']).values;gi=pd.factorize(d.g)[0];K=gi.max()+1;rg=np.random.default_rng(1);f=lambda w:(w*x*y).sum()/(w*x*x).sum()
    bs=[f(np.bincount(rg.integers(0,K,K),minlength=K)[gi]) for _ in range(B)];return f(np.ones(len(d))),*np.percentile(bs,[2.5,97.5]),len(d)
B=P[P.brain.notna()];top=[g for _,g in sorted((sl(B[B.g!=g],'brain','phyloP100way_12',1)[0],g) for g in B.g.unique())[:3]]
for l,x in [('all',[]),('minus three dN/dS genes',T3)]+[('minus '+g,[g]) for g in T3]+[('minus phyloP top three '+','.join(top),top),('minus all',T3+top)]:
    for c in('phyloP100way_12','phyloP100way_3'):print(l,c,'%.2f (%.2f to %.2f) n=%d'%sl(P[~P.g.isin(x)],'brain',c))
