import csv,gzip,re,collections,pickle,json
D='PROJECT/case-search/tables/'
S=list(csv.DictReader(open(D+'swap_pairs.csv')));T=[]
for k,r in enumerate(S):
    for s,o in('AB','BA'):
        a=tuple(map(int,r['exon_'+s].split('-')));b=tuple(map(int,r['exon_'+o].split('-')));T.append(dict(k=k,g=r['gene'],ch=r['chrom'][3:],st=r['strand'],side=s,a=a,b=b,ann=r[f'{s}_annotation']))
by=collections.defaultdict(list)
for t in T:by[t['ch']].append(t)
M,G=pickle.load(open('/tmp/gt/G.pkl','rb'));tx=collections.defaultdict(list)
for t,r in list(G.items())+list(M.items()):tx[r['g']].append((t,sorted(r['ex'])))
# shared position: exon +-2 in a coding transcript that uses the partner exon and not this exon
def shared(t,p,q):
    if q>=t['b'][0]-2 and p<=t['b'][1]+2:return 'partner exon'
    for n,ex in tx[t['g']]:
        if t['b'] in ex and t['a'] not in ex and any(q>=x-2 and p<=y+2 for x,y in ex):return n
    return ''
V=[];allp=set()
for l in gzip.open('/tmp/cv/clinvar_20261221.vcf.gz','rt'):
    if l[0]=='#':continue
    c=l.rstrip('\n').split('\t')
    if c[0] not in by:continue
    p=int(c[1]);n=len(c[3])
    for t in by[c[0]]:
        if p>t['a'][1]+2 or p+n-1<t['a'][0]-2:continue
        i=dict(x.split('=',1) for x in c[7].split(';') if '=' in x);sig=i.get('CLNSIG','')
        if not re.match(r'(Pathogenic|Likely_pathogenic)',sig):continue
        allp.add((t['k'],t['side'],c[2]))
        if not re.search('nonsense|frameshift|splice_donor|splice_acceptor',i.get('MC','')):continue
        a=(p+1,p+n-1) if n>1 else (p,p) if len(c[4])==1 else (p,p+1)
        if a[0]>t['a'][1]+2 or a[1]<t['a'][0]-2:continue
        big=n>50 or len(c[4])>50
        V.append(dict(gene=t['g'],pair=t['k'],side=t['side'],exon=f"chr{c[0]}:{t['a'][0]}-{t['a'][1]}",annotation=t['ann'],vid=c[2],pos=p,ref=c[3][:15],alt=c[4][:15],sig=sig,rev=i.get('CLNREVSTAT',''),mc=re.sub(r'SO:\d+\|','',i['MC']),disease=i.get('CLNDN',''),shared='large' if big else shared(t,*a)))
ids={v['vid'] for v in V};sub=collections.defaultdict(list)
for l in gzip.open('/tmp/cv/submission_summary.txt.gz','rt'):
    c=l.rstrip('\n').split('\t')
    if c[0] in ids:sub[c[0]].append(dict(sig=c[1],date=c[2],desc=c[3],pheno=c[5],rev=c[6],method=c[7],obs=c[8],by=c[9],scv=c[10]))
json.dump((V,sub),open('/tmp/phkb/scan.json','w'))
print('P/LP any',len(allp),'LoF rows',len(V),'unique',len(ids),'genes',len({v['gene'] for v in V}),'pairs',len({v['pair'] for v in V}))
u=[v for v in V if not v['shared']];print('twin-specific',len({v['vid'] for v in u}),'genes',len({v['gene'] for v in u}));print('shared/large',[(v['gene'],v['vid'],v['pos'],v['shared']) for v in V if v['shared']])
d=collections.defaultdict(collections.Counter)
for v in u:
    for x in v['disease'].split('|'):d[(v['gene'],v['pair'],v['side'],v['annotation'])][x]+=1
for k,c in sorted(d.items()):print(k,sum(1 for v in u if (v['gene'],v['pair'],v['side'])==k[:3]),dict(c.most_common(9)))
