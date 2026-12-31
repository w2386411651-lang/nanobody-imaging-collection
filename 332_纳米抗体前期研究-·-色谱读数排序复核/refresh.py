"""Fill the local chart from verified aggregates. No network."""
from pathlib import Path
import json,re
p=Path('index.html')
s=p.read_text(encoding='utf-8')
import csv
q=json.loads(Path('results.json').read_text(encoding='utf-8'))
data={'panels':q['panels'],'example':{'0':[],'6663':[]}}
def tab(n):return csv.DictReader(Path(n).read_text(encoding='utf-8').splitlines())
for v in tab('intervals.csv'):
    k='0' if v['panel']=='upper' else '6663'
    dest=data['panels'][k][v['case']].setdefault('boxes',[])
    assert int(v['index_0'])==len(dest)
    dest.append([float(v[t+'_pct']) for t in ('x_lo','x_hi','y_lo','y_hi')])
for v in tab('constructed.csv'):
    k='0' if v['panel']=='upper' else '6663'
    data['example'][k].append([float(v['x_pct']),float(v['y_pct'])])
body=json.dumps(data,separators=(',',':'))
assert '<' not in body
html,n=re.subn('(<script id="local" type="application/json">).*?(</script>)',lambda m:m[1]+body+m[2],s,flags=re.S)
assert n==1
p.write_bytes(html.encode('utf-8'))
