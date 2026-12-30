import pandas as pd,numpy as np,pickle,pysam,os,collections
from concurrent.futures import ThreadPoolExecutor
import threading
A,MX2,*_=pd.read_pickle('/tmp/cs/roles.pkl');CV=pd.read_pickle('/tmp/cs/CV.pkl');M_t,G_t=pickle.load(open('/tmp/gt/G.pkl','rb'))
os.chdir('/tmp/cs');u='https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta';L=threading.local()
S=sorted(set(MX2.i)|set(MX2.j))
def f(i):
    if not hasattr(L,'f'):L.f=pysam.FastaFile(u)
    r=A.loc[i];return i,L.f.fetch(r.ch,r.s-4,r.e+3).upper()
if not os.path.exists('XS.pkl'):
    with ThreadPoolExecutor(12) as P:pickle.dump(dict(P.map(f,S)),open('XS.pkl','wb'))
XS=pickle.load(open('XS.pkl','rb'))
rc=lambda s:s[::-1].translate(str.maketrans('ACGT','TGCA'))
cod={a+b+c:x for (a,b,c),x in zip(((a,b,c) for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG')}
key={(r.ch,r.s,r.e,r.st):i for i,r in A.loc[S].iterrows()};ph=collections.defaultdict(collections.Counter)
for src in(G_t,M_t):
    for t,r in src.items():
        c=sorted(r['cds'],reverse=r['st']=='-');n=0
        for a,b in c:
            i=key.get((r['ch'],a,b,r['st']))
            if i is not None:ph[i][n%3]+=1
            n+=b-a+1
def prot(i):
    r=A.loc[i];s=XS[i][3:-3] if False else XS[i];s=s[3:-3] ;s=s if r.st=='+' else rc(s);p=ph[i].most_common(1)[0][0];o=(3-p)%3
    return ''.join(cod[s[k:k+3]] for k in range(o,len(s)-2,3)),o
import difflib
def nw(a,b):
    n,m=len(a),len(b);D=np.zeros((n+1,m+1));D[:,0]=-2*np.arange(n+1);D[0]=-2*np.arange(m+1)
    for x in range(1,n+1):
        for y in range(1,m+1):D[x,y]=max(D[x-1,y-1]+(2 if a[x-1]==b[y-1] else -1),D[x-1,y]-2,D[x,y-1]-2)
    x,y=n,m;mp={}
    while x and y:
        if D[x,y]==D[x-1,y-1]+(2 if a[x-1]==b[y-1] else -1):x-=1;y-=1;mp[x]=y
        elif D[x,y]==D[x-1,y]-2:x-=1
        else:y-=1
    return mp
by={c:d.sort_values('pos') for c,d in CV[CV.ref.isin(list('ACGT'))&CV.alt.isin(list('ACGT'))].groupby('ch')}
def mis(i,p,o):
    r=A.loc[i];d=by[r.ch];d=d[(d.pos>=r.s)&(d.pos<=r.e)];q=[];s=XS[i][3:-3];s=s if r.st=='+' else rc(s)
    for v in d.itertuples():
        k=v.pos-r.s if r.st=='+' else r.e-v.pos;j=(k-o)//3
        if j<0 or j>=len(p):continue
        c=s[o+3*j:o+3*j+3];al=v.alt if r.st=='+' else rc(v.alt);w=(k-o)%3;n=c[:w]+al+c[w+1:];a2=cod[n]
        if a2!=p[j] and a2!='*':q.append((j,p[j],a2,v.vid,v.sig,v.star,v.pos,v.ref,v.alt))
    return q
cl=lambda s:'P' if s.startswith(('Pathogenic','Likely_pathogenic')) else 'B' if s.startswith(('Benign','Likely_benign')) else 'C' if s.startswith('Conf') else 'V' if s.startswith('Unc') else 'N'
R=[];I=[]
for m in MX2.itertuples():
    (pa,oa),(pb,ob)=prot(m.i),prot(m.j)
    if '*' in pa[:-1] or '*' in pb[:-1]:print('stop',m.g,pa,pb);continue
    mp=nw(pa,pb);idn=sum(pa[x]==pb[y] for x,y in mp.items())/max(len(pa),len(pb));I.append((m.g,m.Lx,m.Ly,round(idn,2),pa,pb))
    va,vb=mis(m.i,pa,oa),mis(m.j,pb,ob);inv={y:x for x,y in mp.items()}
    for i,j,x,y,q,mm in((m.i,m.j,va,vb,pb,mp),(m.j,m.i,vb,va,pa,inv)):
        for v in x:
            h=mm.get(v[0]);tw=[w for w in y if w[0]==h]
            R.append(dict(g=m.g,exon=i,twin=j,kind=A.kind[i],id=idn,res=v[0],ra=v[1],aa=v[2],vid=v[3],sig=v[4],star=v[5],pos=v[6],cl=cl(v[4]),h=h,hra=q[h] if h is not None else None,twP=sum(cl(w[4])=='P' for w in tw),twB=sum(cl(w[4])=='B' for w in tw),same=sum(cl(w[4])=='P' and w[2]==v[2] for w in tw),tw=';'.join(f'{w[1]}>{w[2]}:{w[3]}:{cl(w[4])}{w[5]}' for w in tw)))
I=pd.DataFrame(I,columns='g Lx Ly id pa pb'.split()).sort_values('id',ascending=False);R=pd.DataFrame(R)
I.to_pickle('I.pkl');R.to_pickle('R.pkl');pd.set_option('display.width',250)
print(len(I),'identity>=.3',(I.id>=.3).sum());print(I[['g','Lx','Ly','id']].to_string(index=False,header=False).replace('\n',' | '))
H=R[(R.id>=.3)&R.h.notna()&(R.ra==R.hra)];print('missense in aligned conserved residues',len(H),H.g.nunique())
print(H.groupby(['cl',H.twP>0]).size().unstack(fill_value=0).to_string())
print('ex genes',H[H.twP>0].groupby(['g','cl']).size().unstack(fill_value=0).to_string())
print(H[(H.twP>0)&H.cl.isin(list('PBVC'))][['g','kind','ra','res','aa','vid','cl','star','same','tw']].to_string(index=False))
