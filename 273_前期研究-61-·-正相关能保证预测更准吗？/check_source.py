"""Optional. Compare the paper totals to the fixed public JSON in one pass."""
from decimal import Decimal
from collections import defaultdict
from pathlib import Path
from hashlib import sha256
import json,sys,csv

def number(t):
    val=Decimal(str(t))*100
    assert int(val)==val
    return int(val)

def check(path):
    raw=path.read_bytes()
    assert sha256(raw).hexdigest()=='034ca70c553680690310b03fafc891dea3ed547483f200460a443d264bafdae8'
    records=json.loads(raw,parse_float=Decimal)
    assert len(records)==548
    paper=defaultdict(lambda:[0]*5)
    for row in records:
        if row['Origin']['Source']['value'] not in ('Llama','Camel','Alpaca'): continue
        x=row['Tm']['Circular dichroism']['value']
        if x is None: continue
        y=row['Tm']['Refolding (%)']['value']
        key=row['Info']['Reference']['DOI'].split('doi.org/')[-1].split('/doi/')[-1].lower()
        r=paper[key]
        if y is None:r[1]+=1;r[3]+=number(x)
        else:r[0]+=1;r[2]+=number(x);r[4]+=number(y)
    keys=sorted(paper,key=lambda k:(-paper[k][0],-paper[k][1],k))
    with open(Path(__file__).parent/'source/inputs.csv',encoding='utf8')as f: rows=list(csv.reader(f))[1:]
    for j,(k,r)in enumerate(zip(keys,rows,strict=True),1):
        assert r[0]==f'P{j:02d}' and paper[k]==list(map(int,r[1:6]))
        assert r[6]==('38800'if j==27 else '')
    known={16:'10.1074/jbc.m111.242818',18:'10.1096/fj.201903231r',20:'10.1016/j.jmb.2008.01.022',
        27:'10.1110/ps.34602',28:'10.2967/jnumed.109.069823',29:'10.1016/j.jim.2011.06.017',30:'10.1038/s41598-021-98977-8'}
    for j,doi in known.items():assert keys[j-1]==doi,j
    assert sum(paper[keys[j-1]][1] for j in known)==78
    assert len(rows)==31
    print('31 publication aggregates and seven source keys verified. Supplement is a separate original-table check.')

if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:raise SystemExit('Use python check_source.py path/to/database.json')
    check(Path(sys.argv[1]))
