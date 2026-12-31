"""Optional snapshot check. Only literal JSON data are parsed. No scripts are executed."""
from pathlib import Path
import hashlib,json,ast,csv,sys
from collections import defaultdict,Counter
from decimal import Decimal

def num(z):
    t=Decimal(str(z))*100
    assert int(t)==t
    return int(t)

def table(name,sha):
    raw=Path(name).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==sha
    s=raw.decode('utf8')
    if len(raw)>2000000 and "JSON.parse(" in s:
        a=s.index("JSON.parse('[{\"id\":\"00001")+11
        b=s.index("}]')",a)+3
        s=ast.literal_eval(s[a:b])
    rows=json.loads(s,parse_float=Decimal)
    values=defaultdict(lambda:[0]*5);raw_refs=set()
    for p in rows:
        doi=p['Info']['Reference']['DOI']
        if doi:raw_refs.add(doi)
        if p['Origin']['Source']['value']not in ['Camel','Llama','Alpaca']:continue
        x=p['Tm']['Circular dichroism']['value']
        if x is None:continue
        y=p['Tm']['Refolding (%)']['value']
        t=values[doi.split('doi.org/')[-1].split('/doi/')[-1].lower()]
        if y is None:t[1]+=1;t[3]+=num(x)
        else:t[0]+=1;t[2]+=num(x);t[4]+=num(y)
    print(len(rows),len(raw_refs),len(values),sum(t[0]+t[1]for t in values.values()),sum(t[0]for t in values.values()))
    return dict(values)
def verify(old,new):
    a=table(old,'034ca70c553680690310b03fafc891dea3ed547483f200460a443d264bafdae8')
    b=table(new,'e05384a48ed64a2d08f8a4b03b23660f291b64105b8d81c7b3367c687f77df56')
    assert a==b and len(a)==31
    keys=sorted(a,key=lambda k:(-a[k][0],-a[k][1],k))
    with open(Path(__file__).parent/'source/articles.csv',encoding='utf8')as fp:
        rows={r['id']:r for r in csv.DictReader(fp)}
    for j,k in enumerate(keys[:15],1):
        r=rows[f'P{j:02}']
        assert [int(r[h])for h in ('n','X100','Y100')]==[a[k][h]for h in (0,2,4)]
    assert a[keys[9]][1]==5 and a[keys[9]][3]==30200
    print('Two versions agree on 31 papers. Original 15 aggregates verified.')
if __name__=='__main__':
    if len(sys.argv)!=3 or not __debug__:raise SystemExit('python versions.py database.json published.txt')
    verify(*sys.argv[1:])
