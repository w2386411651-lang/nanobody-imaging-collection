"""Documentary checks and aggregate-only analysis of fixed public data, Python 3.10+."""
import sys, hashlib, io, csv, json, math, logging, base64
from collections import Counter
from statistics import mean, median, correlation, pstdev
from pathlib import Path
from urllib.request import urlopen
from xml.etree import ElementTree as ET

def require(condition, msg):
    if not condition:
        raise ValueError(msg)

def read_all(fetch=False):
    cache=Path('inputs')
    cache.mkdir(exist_ok=True)
    data={}
    for name,meta in json.loads(Path('sources.json').read_bytes()).items():
        loc=cache/name
        if loc.is_file():
            b=loc.read_bytes()
        elif fetch:
            if 'revisions' in meta:
                api='https://api.github.com/repos/Valdes-Tresanco-MS/NbThermo/git/blobs/'
                try:
                    with urlopen(api+loc.stem,timeout=90) as resp:
                        b=base64.b64decode(json.load(resp)['content'])
                except OSError:
                    with urlopen(meta['url'],timeout=90) as resp:
                        b=resp.read()
            else:
                with urlopen(meta['url'], timeout=100) as resp:
                    b=resp.read()
        else:
            raise FileNotFoundError(f'{loc} missing. See README.md or use --fetch')
        require(hashlib.sha256(b).hexdigest()==meta['sha256'],name+' changed')
        if not loc.exists():
            loc.write_bytes(b)
        data[name]=b
    return data

def get_pdf(b):
    from pypdf import PdfReader
    logging.getLogger('pypdf').setLevel(logging.ERROR)
    pdf=PdfReader(io.BytesIO(b))
    def lines(page,anchor):
        text=pdf.pages[page-1].extract_text().split(anchor)[1]
        out=[s.split() for s in text.splitlines() if s.startswith('cAb-')]
        require(len(out)==6 and len({r[0] for r in out})==6,'PDF layout')
        return out
    u=lines(3,'Table 1. Kinetic')
    v=lines(11,'Table 5. Overview')
    require([r[0] for r in u]==[r[0] for r in v],'table order')
    return [r[0][4:] for r in u],[float(r[-3]) for r in v],[float(r[-2]) for r in v],[float(r[-1]) for r in u]

def extract(asset):
    s=asset.decode('utf8')
    i=s.rfind("JSON.parse('",0,s.index('Refolding (%)'))
    require(i>=0,'literal not found')
    literal=s[i+12:s.index("')",i+12)]
    require(literal.startswith('[{') and literal.endswith('}]'),'format')
    return json.loads(literal.replace(r'\x',r'\u00'))

def rank(values):
    pos=1
    d={}
    for k,n in sorted(Counter(values).items()):
        d[k]=pos+(n-1)/2
        pos+=n
    return [d[x] for x in values]

def linked(x,y):
    return {'pearson':correlation(x,y),'spearman':correlation(rank(x),rank(y))}

def summary(a):
    return [min(a),median(a),max(a)]

cd='Circular dichroism'
ref='Refolding (%)'
paper='10.1110/ps.34602'
def doi(t):
    return (t['Info']['Reference']['DOI'] or '').split('doi.org/')[-1]
def value(t,m=cd):
    return t['Tm'][m]['value']
def name(t):
    return t['Info']['Name']['value'].strip().removeprefix('Nb')

def membership(R):
    return [t for t in R if doi(t)==paper]

def archives(files,db,q):
    require(files['NbThermo_database.json'].replace(b'\r\n',b'\n')==files['database.json'],'JSON copies disagree')
    report={}
    for key,b in files.items():
        if not key.endswith('.bin'):continue
        rows=extract(b)
        git=hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
        require(files[git+'.bin']==b and membership(rows)==q,'version disagreement')
        report[key]=dict(n=len(rows),object=git,matching=6)
    require(len(db)==548 and len(report)==4,'object count')
    return report

def papers(files,by):
    z=ET.fromstring(files['PMC8523659.xml'])
    abstract=''.join(z.find('.//abstract').itertext())
    require('differential scanning calorimetry (DSC)' in abstract and '64.8' in abstract,'DSC check')
    found=[''.join(r.itertext()).replace('\u2009','') for r in z.find('.//table-wrap').findall('.//tr')]
    require(any(k.startswith('Z2664.8±0.4') for k in found),'DSC table 1')
    t=by['00519']
    require(doi(t).endswith('98977-8') and name(t)=='Z26' and value(t)==65 and value(t,'DSC') is None,'method check')
    z=ET.fromstring(files['PMC11730357.xml'])
    require('nanoDSF, DSF, DSC, CD' in ''.join(z.itertext()),'method hierarchy')
    nb=json.loads(files['multi.ipynb'])
    require(any('NbThermo.00130/NbThermo.00116' in s for c in nb['cells'] for s in c['source']),'duplicate pair')

def recovery(db,idx,x,y):
    base=[(doi(t),t['id'],value(t),value(t,ref)) for t in db
          if t['Origin']['Source']['value'] in ('Camel','Llama','Alpaca') and value(t) is not None]
    missing_counts=Counter(g for g,i,v,w in base if w is None)
    require(len(base)==279 and len(missing_counts)==17 and sum(missing_counts.values())==191,'cohort')
    require({g:missing_counts[g] for g in (paper,'10.1096/fj.201903231R','10.2967/jnumed.109.069823','10.1016/j.jim.2011.06.017','10.1038/s41598-021-98977-8')}==
            dict(zip([paper,'10.1096/fj.201903231R','10.2967/jnumed.109.069823','10.1016/j.jim.2011.06.017','10.1038/s41598-021-98977-8'],[6,22,3,1,1])),'source counts')
    out={}
    for drop in [False,True]:
        for label,selected in [('base',[]),('matched',[0,5]),('three',[0,1,5]),('paper',range(6)),('name_only',range(6))]:
            all_rows=[]
            for g,i,v,w in base:
                if drop and i=='00519':continue
                if i in idx and idx[i] in selected:
                    j=idx[i]
                    if label=='matched':require(x[j]==v,'non-exact join')
                    v,w=(v if label=='name_only' else x[j]),y[j]
                all_rows.append((g,v,w))
            obs=[(g,v,w) for g,v,w in all_rows if w is not None]
            xs=[v for _,v,_ in obs]
            ys=[w for _,_,w in obs]
            missing=[v for _,v,w in all_rows if w is None]
            z=linked(xs,ys)
            groups=sorted({g for g,_,_ in obs})
            loo=[linked(*zip(*[(v,w) for g,v,w in obs if g!=h])) for h in groups]
            n=len(xs); m=len(missing)
            r0=-z['pearson']*n*pstdev(xs)/(m*pstdev(missing))
            # Missing group has exactly the observed response distribution in fractional mass.
            norm=len(all_rows)*pstdev(xs+missing)
            lo,hi=[(z['pearson']*n*pstdev(xs)+
                   math.fsum((v-mean_m)*(w-mean_y) for v,w in
                        zip(sorted(missing*n),sorted(ys*m,reverse=rev)))/(n*pstdev(ys)))/norm
                   for mean_m,mean_y in [(mean(missing),mean(ys))] for rev in [True,False]]
            out[label+('_without_519' if drop else '')]=dict(N=n+m,paired=n,missing=m,coverage=n/(n+m),
                n_sources=len(groups),**z,loo={k:summary([i[k] for i in loo]) for k in z},
                required_missing=r0,full_range=[lo,hi])
    return out

def rows(b):
    return csv.DictReader(io.StringIO(b.decode('utf-8-sig')))

def downstream(files,by,idx,x):
    t=[(e['id'],e['exp_method'],float(e['tm'])) for e in rows(files['dataset_640.csv'])]
    require(t==[(e['Id'],e['Experimental method'],float(e['Measured apparent melting temperature (C)'])) for e in rows(files['public.csv'])],'640 tables')
    published={i:v for i,m,v in t}
    require(len(t)==len(published)==640,'unique ids')
    pairs=Counter()
    links={}
    for line,(i,m,v) in enumerate(t,2):
        ids=i.split('/')
        dbkeys=[key.split('.')[1] for key in ids if key.startswith('NbThermo.')]
        if len(ids)==len(dbkeys)==2:
            a,b=[value(by[k],m) for k in dbkeys]
            require(a is not None and b is not None and abs((a+b)/2-v)<1e-8,'arithmetic mean')
            pairs[m]+=1
        for key in dbkeys:
            if key in idx or key=='00519':
                require(key not in links,'duplicate source id')
                links[key]=(i,m,v,line)
    require(set(links)==set(idx)|{'00519'} and sum(pairs.values())==15,'linkage counts')
    scenario={}
    route=[]
    for key,j in idx.items():
        i,m,v,line=links[key]
        if m!=cd:
            require(m=='nanoDSF' and key in ['00112','00113'],'priority')
            test=v;case='other_method'
        elif '/' not in i:
            require(value(by[key])==v,'direct')
            test=x[j];case='single'
        else:
            require(i=='NbThermo.00116/NbThermo.00130' and name(by['00130'])==name(by[key]),'merged identity')
            test=(x[j]+value(by['00130']))/2;case='two_source_mean'
        if test!=v:scenario[i]=test
        route.append([line,case,v,test])
    require(links['00519'][1:3]==(cd,65.0),'secondary method')
    direct={k:v for k,v in scenario.items() if '/' not in k}
    require((len(scenario),len(direct))==(3,2),'scenarios')
    return published,dict(pairs=dict(pairs),route=route),{
        'direct':(direct,None),'with_mean':(scenario,None),
        'drop519_only':({},links['00519'][0]),'with_mean_drop519':(scenario,links['00519'][0])}

def scores(files,published,cases):
    tables={}
    for key,b in files.items():
        if not key.endswith('_pred.csv'):continue
        columns={}
        observed=set()
        for t in rows(b):
            i,s=t.pop('id').rsplit('_',1)
            require(i not in observed and float(t.pop('tm'))==float(s)==published[i],'prediction key/target')
            observed.add(i)
            for k,v in t.items():
                u=list(map(float,v.split('_')))
                require(len(u)==3 and all(math.isfinite(j) for j in u),'repeat count')
                columns.setdefault(k,{})[i]=u
        require(observed==set(published),'prediction coverage')
        tables[key]=columns
    common=set.intersection(*[set(v) for v in tables.values()])
    require(len(common)==8 and len(tables)==7 and sum(map(len,tables.values()))==64,'matrix size')
    stats={}
    for case,(replace,drop) in cases.items():
        subset=[i for i in published if i!=drop]
        bound=math.fsum(abs(v-published[i]) for i,v in replace.items())/len(subset)
        acc={'all':[],'common':[]}
        for tab in tables.values():
            for col,a in tab.items():
                def loss(new,ids):
                    err=[abs(p-new.get(i,published[i])) for i in ids for p in a[i]]
                    return mean(err),math.sqrt(mean(v*v for v in err))
                base=loss({},published)
                after=loss(replace,subset)
                same_n=loss({},subset) if drop else base
                require(abs(after[0]-same_n[0])<=bound+1e-10,'MAE bound')
                v=(after[0]-base[0],after[1]-base[1])
                acc['all'].append(v)
                if col in common:acc['common'].append(v)
        info=dict(n=len(subset),changed=len(replace),same_denominator_bound=bound)
        for k,v in acc.items():
            info[k]={}
            for a,r in zip(['mae','rmse'],zip(*v)):
                info[k][a]=dict(columns=len(r),delta=summary(r),lower=sum(e<0 for e in r),higher=sum(e>0 for e in r))
        stats[case]=info
    return stats

def calculate(files):
    keys,x,y,kd=get_pdf(files['dumoulin.pdf'])
    db=json.loads(files['database.json']);q=membership(db)
    by={t['id']:t for t in db}
    require(len(by)==len(db) and [e['id'] for e in q]==[str(i).zfill(5) for i in range(112,118)],'ordered IDs')
    require(all(value(t,ref) is None for t in q),'missing readouts')
    idx={t['id']:keys.index(name(t)) for t in q}
    j=list(idx.values())
    require(sorted(j)==list(range(6)),'one-to-one')
    xd=[value(t) for t in q]
    kd_db=[t['Binding']['Antigen1']['affinity'] for t in q]
    require(xd==x and kd_db==kd,'table-order vectors')
    a=[x[i] for i in j];c=[kd[i] for i in j];b=[y[i] for i in j]
    diff=[v-w for v,w in zip(xd,a)]
    require(Counter(zip(xd,kd_db))==Counter(zip(a,c)),'joint distribution')
    require(all((v!=w)==(r!=s) for v,w,r,s in zip(xd,a,kd_db,c)),'same mismatches')
    papers(files,by)
    published,result,cases=downstream(files,by,idx,x)
    out=dict(archives=archives(files,db,q),row_order=[i+1 for i in j],temperature_gap=diff,
        mismatched=sum(t!=0 for t in diff),sum_absolute=sum(map(abs,diff)),local_table=linked(a,b),
        local_name_only=linked(xd,b),cohort=recovery(db,idx,x,y),downstream=result,scores=scores(files,published,cases))
    buf=io.StringIO(newline='')
    w=csv.writer(buf,lineterminator='\n')
    w.writerow(['slot','source_row_by_name','db_tm','paper_tm','db_kd','paper_kd','paper_cd_percent','csv_line','route','published_tm','scenario_tm'])
    for pos,vals in enumerate(zip(j,xd,a,kd_db,c,b,result['route'])):
        i,u,v,d,e,r,path=vals
        w.writerow([chr(65+pos),i+1,u,v,d,e,r,*path])
    return {'summary.json':(json.dumps(out,indent=2)+'\n').encode(),'trace.csv':buf.getvalue().encode()}

if __name__=='__main__':
    out=calculate(read_all('--fetch' in sys.argv))
    for key,b in out.items():
        if '--write' in sys.argv:Path(key).write_bytes(b)
        elif key.endswith('.json'):
            old=json.loads(Path(key).read_bytes())
            def near(x,y):
                if type(x)==dict:return x.keys()==y.keys() and all(near(x[i],y[i]) for i in x)
                if type(x)==list:return len(x)==len(y) and all(near(a,b) for a,b in zip(x,y))
                if type(x)==float:return math.isclose(x,y,rel_tol=1e-10,abs_tol=1e-11)
                return x==y
            require(near(json.loads(b),old),'aggregate mismatch')
        else:require(Path(key).read_bytes()==b,'CSV discrepancy')
    print('PASS | primary tables, field order, sources, 640 keys, aggregate sensitivity')
