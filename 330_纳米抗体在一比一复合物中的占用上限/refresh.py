"""Populate local interactive chart with the verified summaries and display traces."""
from pathlib import Path
import json,re,csv
p=Path('index.html')
s=p.read_text(encoding='utf8')
q=json.loads(Path('results.json').read_bytes())
d={k:q[k] for k in ('mixtures','moments','plots')}
d['trace']={'B':[],'C':[]}
for v in csv.DictReader(Path('traces.csv').read_text(encoding='utf8').splitlines()):
    d['trace'][v['panel']].append([round(float(v['s_display']),5),round(float(v['nanobody_pixels']),3)])
d['axis']=[[x/100,y[1],z[0]] for x,y,z in zip(q['observed']['x'][:9],q['axis_audit']['b1'],q['axis_audit']['a1'])]
d['example']=q['axis_audit']['optical']['8'][1]
body=json.dumps(d,separators=(',',':'))
assert '<' not in body
s,n=re.subn('(<script id="local" type="application/json">).*?(</script>)',lambda m:m[1]+body+m[2],s,flags=re.S)
assert n==1
p.write_bytes(s.encode())
