import gzip,sys,re,json
g=set(json.load(open('/tmp/orth/genes.json')));f=sys.argv[1];o={};k=None
for l in gzip.open(f,'rt'):
    if l[0]=='>':
        m=re.findall(r'\(([^()\s]+)\)',l);k=None
        for x in m:
            if x.upper() in g and 'mRNA' in l:k=x.upper()+'|'+l[1:].split()[0];o[k]=[];break
    elif k:o[k].append(l.strip())
json.dump({a:''.join(b) for a,b in o.items()},open(f.replace('.fna.gz','.json'),'w'));print(f,len(o),len({a.split('|')[0] for a in o}))
