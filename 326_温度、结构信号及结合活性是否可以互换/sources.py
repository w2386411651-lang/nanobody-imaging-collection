"""Rebuild source-level counts without exporting author or sample names."""
from pathlib import Path
import hashlib,itertools,json,sys,unicodedata,math,csv,io
from collections import defaultdict, Counter
from itertools import combinations
from statistics import mean,median,correlation
from urllib.request import urlopen
from xml.etree import ElementTree as ET

def inputs(fetch=False):
    d=Path('inputs')
    d.mkdir(exist_ok=True)
    for key,s in json.loads(Path('sources.json').read_bytes()).items():
        if key=='table2b.csv':
            assert hashlib.sha256(Path(key).read_bytes()).hexdigest()==s['transcription_sha256']
            continue
        path=d/key
        if path.exists():b=path.read_bytes()
        elif fetch:
            with urlopen(s['url'],timeout=100) as resp:
                b=resp.read()
        else:raise FileNotFoundError('See README.md for '+key)
        if hashlib.sha256(b).hexdigest()!=s['sha256']:
            if key in ['epm.json','oa.json','xref.json'] and fetch:
                print(key,'index refreshed. Source-level outputs will be compared to archived counts.')
            else:raise ValueError('hash mismatch '+key)
        if not path.exists():path.write_bytes(b)
    return d

def bibliographic(path):
    def norm(s):
        return ''.join(a for a in unicodedata.normalize('NFKD',s.casefold()) if a.isascii() and a.isalpha())
    a=json.loads((path/'oa.json').read_bytes())['results']
    m={item['doi'].lower().removeprefix('https://doi.org/'):
       [u['author']['id'] for u in item['authorships'] if u['author']['id']] for item in a}
    b=json.loads((path/'epm.json').read_bytes())['resultList']['result']
    names={item['doi'].lower():[(norm(u['lastName']),norm(u['initials'])[:1]) for u in item['authorList']['author']] for item in b}
    cross=json.loads((path/'xref.json').read_bytes())['message']
    assert cross['DOI'].lower() not in names
    names[cross['DOI'].lower()]=[(norm(u['family']),norm(u['given'])[:1]) for u in cross['author']]
    assert len(m)==35 and set(m)==set(names) and all(u and v for g in names.values() for u,v in g)
    return m,names

def data(path):
    rows=json.loads((path/'database.json').read_bytes())
    d=defaultdict(list)
    for t in rows:
        if t['Origin']['Source']['value'] not in ['Camel','Llama','Alpaca']: continue
        tm=t['Tm']['Circular dichroism']['value']
        if tm is None:continue
        g=t['Info']['Reference']['DOI'].split('doi.org/')[-1].split('/doi/')[-1].lower()
        d[g].append((tm,t['Tm']['Refolding (%)']['value']))
    o={k:[(v,w) for v,w in R if w is not None] for k,R in d.items()}
    o={k:v for k,v in o.items() if v}
    assert len(d)==31 and sum(map(len,d.values()))==279
    assert len(o)==15 and sum(map(len,o.values()))==88
    return d,o

def counts(data):
    a=Counter(((x-u)*(y-v)>0)-((x-u)*(y-v)<0) for (x,y),(u,v) in combinations(data,2))
    return [a[1],a[-1],a[0]]

def network(groups,auth,threshold):
    remaining=set(groups)
    edges={g:{h for h in groups if g!=h and len(set(auth[g])&set(auth[h]))>=threshold} for g in groups}
    components=[]
    while remaining:
        S={min(remaining)}
        while True:
            nextset=S|set.union(*(edges[t] for t in S))
            if S==nextset:break
            S=nextset
        remaining-=S
        components.append(S)
    def maximum(sub):
        if not sub:return 0
        if not any(edges[a]&sub for a in sub):return len(sub)
        x=max(sorted(sub),key=lambda a:len(edges[a]&sub))
        return max(maximum(sub-{x}),1+maximum(sub-{x}-edges[x]))
    return dict(pairs=sum(map(len,edges.values()))//2,components=sorted(map(len,components),reverse=True),
          largest_disjoint=sum(map(maximum,components)),last_author=sorted(Counter(auth[x][-1] for x in groups).values(),reverse=True),
          max_shared=max(Counter(t for g in groups for t in set(auth[g])).values()))

def build(path):
    m,n=bibliographic(path)
    d,o=data(path)
    v={k:counts(a) for k,a in o.items() if sum(counts(a)[:2])}
    assert len(v)==9 and set(d)<=set(m)
    overlaps={}
    for tag,groups in [('all',d),('paired',o),('informative',v)]:
        ov={}
        for threshold in [1,2,3]:
            metric=lambda q,a,b:len(set(q[a])&set(q[b]))>=threshold
            diff=sum(metric(m,a,b)!=metric(n,a,b) for a,b in combinations(groups,2))
            if threshold<3: assert diff==0
            ov[str(threshold)]=dict(id=network(groups,m,threshold),names=network(groups,n,threshold),different_edges=diff)
        overlaps[tag]=ov
    # Two most frequent IDs in the direction-informative subgroup.
    def exposure(auth):
        cover=Counter(u for k in v for u in set(auth[k]))
        major={j for j,p in cover.items() if p==max(cover.values())}
        assert len(major)==2
        assert all(not major.intersection(auth[k]) or major<=set(auth[k]) for k in d)
        return {k for k in d if major<=set(auth[k])}
    core=exposure(m)
    assert core==exposure(n)
    assert len(core&set(v))==8
    sole='10.1074/jbc.m806889200'
    assert set(v)-core=={sole}
    xyz=list(csv.DictReader(Path('table2b.csv').read_text().splitlines()))
    pairs=[(float(r['tm']),float(r['cd_percent'])) for r in xyz if r['tm']!='ND']
    assert len(pairs)==9 and all(Counter(o[sole])[p]==1 for p in pairs)
    assert all(Counter(o[i])&Counter(o[j])==Counter() for i,j in combinations(o,2))
    outputs={}
    for label,keyset in [('shared',core),('other',set(d)-core),('all',set(d))]:
        keys=sorted(keyset)
        group=[r for g in keys for r in o.get(g,[])]
        direct=[v[g] for g in keys if g in v]
        num=sum(len(d[g]) for g in keys)
        outputs[label]=dict(papers=len(keys),paired_papers=len(set(o)&keyset),eligible=len(direct),
           cd=num,paired=len(group),coverage=len(group)/num,raw_r=correlation(*zip(*group)),
           directions=list(map(sum,zip(*(counts(o.get(k,[])) for k in keys)))),
           pair_rate=sum(t[0] for t in direct)/sum(t[0]+t[1] for t in direct),
           equal_rate=mean(a/(a+b) for a,b,_ in direct),more_same=sum(a>b for a,b,_ in direct))
    deletion={}
    for skip in (1,2):
        sets=list(combinations(v.values(),len(v)-skip))
        rates=[(sum(a for a,b,t in s)/sum(a+b for a,b,t in s),mean(a/(a+b) for a,b,t in s)) for s in sets]
        deletion[skip]=dict(count=len(rates),limits=[[min(u),max(u)] for u in zip(*rates)])
    crows=[]
    # Local labels only. No author names or database identifiers in the offline incidence list.
    lists=[{},{}]
    labels=[{},{}]
    for cluster,keys in [('A',core),('B',set(d)-core)]:
        for i,g in enumerate(sorted(keys,key=lambda k:(-len(o.get(k,[])),-len(d[k]),k)),1):
            name=cluster+str(i).zfill(2)
            crows.append([name,len(d[g]),len(o.get(g,[])),*counts(o.get(g,[]))])
            for idx,source in enumerate((m,n)):
                lists[idx][name]=[labels[idx].setdefault(a,len(labels[idx])+1) for a in source[g]]
    buf=io.StringIO(newline='')
    w=csv.writer(buf,lineterminator='\n')
    w.writerow(['source','CD','paired','same','opposite','ties'])
    w.writerows(crows)
    extra={}
    for k in sorted(set(m)-set(d)|{'10.1110/ps.34602'}):
        extra[k]=[len(set(q[k])&set.union(*(set(q[g]) for g in o))) for q in (m,n)]
    for pmc,doi in [('PMC11300276','10.3389/fbioe.2024.1440150'),('PMC5962586','10.1038/s41598-018-26338-z')]:
        doc=ET.parse(path/(pmc+'.xml'))
        assert doc.findtext('.//article-id[@pub-id-type="doi"]').lower()==doi
    z=dict(overlap=overlaps,cohorts=outputs,delete=deletion,aux_author_overlap=extra,
           cross_study_exact_repeats=0,external_table_numeric_matches=len(pairs),
           group_equal_then_paper=mean(outputs[k]['equal_rate'] for k in ('shared','other')))
    return {'support.json':(json.dumps(z,indent=2)+'\n').encode(),'counts.csv':buf.getvalue().encode(),
            'overlaps.json':(json.dumps(dict(zip(['id','names'],lists)),indent=1)+'\n').encode()}

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    for k,b in build(inputs('--fetch' in sys.argv)).items():
        if '--write' in sys.argv:Path(k).write_bytes(b)
        elif k.endswith('.json'):assert json.loads(b)==json.loads(Path(k).read_bytes())
        else:assert b==Path(k).read_bytes()
    print('PASS | 31 CD sources, two authorship comparisons, 9 informative sources')
