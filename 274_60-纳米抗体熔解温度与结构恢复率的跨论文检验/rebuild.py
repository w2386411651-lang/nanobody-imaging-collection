"""Rebuild anonymous paper-level statistics of the fixed public snapshot."""
import sys,json,hashlib,csv,unicodedata
from decimal import Decimal
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
import xml.etree.ElementTree as ET
def dump(name,header,rows):
    with open('source/'+name+'.csv','w',encoding='utf8',newline='')as fp:
        w=csv.writer(fp,lineterminator='\n');w.writerow(header.split());w.writerows(rows)
def units(v):
    p=Decimal(str(v))*100
    assert int(p)==p
    return int(p)
def pair(x,y):return units(x),units(y)
def read_db(path):
    b=path.read_bytes()
    assert hashlib.sha256(b).hexdigest()=='034ca70c553680690310b03fafc891dea3ed547483f200460a443d264bafdae8'
    r=json.loads(b,parse_float=Decimal);assert len(r)==548
    D=defaultdict(list);M=defaultdict(list)
    for t in r:
        if t['Origin']['Source']['value']not in ['Camel','Llama','Alpaca']:continue
        x=t['Tm']['Circular dichroism']['value'];y=t['Tm']['Refolding (%)']['value']
        if x is None:continue
        k=t['Info']['Reference']['DOI'].split('doi.org/')[-1].split('/doi/')[-1].lower()
        if y is None:M[k].append(units(x))
        else:D[k].append(pair(x,y))
    assert len(D)==15 and len(M)==17 and len(set(D)|set(M))==31
    return D,M
def mom(v):
    return [len(v),sum(x for x,y in v),sum(y for x,y in v),sum(x*x for x,y in v),sum(x*y for x,y in v),sum(y*y for x,y in v)]
def build(db):
    d,m=read_db(db)
    allp=Counter(v for k,t in d.items() for v in set(t))
    keys=sorted(set(d)|set(m),key=lambda k:(-len(d.get(k,[])),-len(m.get(k,[])),k))
    ref={k:f'P{j:02}'for j,k in enumerate(keys,1)}
    v='10.1074/jbc.m806889200'
    g='10.1110/ps.34602'
    assert len(m[g])==6 and len(d[v])==13
    t2=[(79.7,93.3),(84.2,93.4),(76.2,93),(79.4,92.6),(82.5,96.3),(78.4,81.6),(79.5,66.7),(70,69.9),(79.9,86.3)]
    t3=[(77.5,41.9),(79.6,39.3),(72,35.3),(74.3,8.1),(63.4,19.3),(79.7,93.3),(82.1,68.1)]
    both=[pair(*p)for p in t2+t3]
    assert len(set(both))==15 and len(set(both)-set(d[v]))==2 and not set(d[v])-set(both)
    double=[pair(*p)for p in [(62,90),(78,91),(76,77),(62,20),(68,30),(60,80)]]
    assert sorted(m[g])==sorted(x for x,y in double)
    dev={ref[k]:u for k,u in d.items()};dup={k:list(dict.fromkeys(u))for k,u in dev.items()}
    cross={k:[p for p in u if allp[p]==1]for k,u in dev.items()}
    print('source with 2B and 3B',ref[v],'external D',ref[g],'repeats between papers',sum(v>1 for v in allp.values()))
    dump('missing','id n_missing sum_X100 sum_XX10000',[[ref[k],len(m[k]),sum(m[k]),sum(t*t for t in m[k])]for k in keys if k in m])
    zz=[]
    for mode,z in [('main',dev),('within',dup),('across',cross),('D',{ref[g]:double}),('uniqueV',{ref[v]:sorted(set(both))}),('allV',{ref[v]:both})]:
        for k,r in sorted(z.items()):zz.append([mode,k,*mom(r)])
    dump('moments','mode id n X Y XX XY YY',zz)
    return dev,ref
if __name__=='__main__':
    build(Path(sys.argv[1]))
