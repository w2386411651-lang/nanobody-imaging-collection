"""Offline certificate checks on the shipped aggregate files. Standard library only."""
from pathlib import Path
import math,json,re,csv
if not __debug__:raise SystemExit('Keep assertions enabled')
def read(n):return json.loads(Path(n+'.json').read_bytes())
def close(x,y):assert abs(x-y)<1e-9,(x,y)
q=read('sensitivity');z=read('versions')
assert [v['n'] for v in z]==[548,552,552,548,548]
assert all(v['by_method']['Circular dichroism']==304 and v['by_method']['Refolding (%)']==107 for v in z)
assert len(q)==3
for k,(n,p,w) in zip(['database','camelids','llama'],[(304,107,190),(279,88,186),(205,70,130)]):
    a=q[k];g=a['source_table']
    assert (a['n'],a['valid'],g[2][1])==(n,p,w)
    assert sum(r[1] for r in g)==n and sum(r[2] for r in g)==p
    assert sum(a['all_pairs'])==p*(p-1)//2
    assert a['leave_one']['pearson'][0]>0 and a['unknown_cov'][0]<0<a['unknown_cov'][1]
    for name,u in a['completion'].items():
        l,h=u['full_range']
        assert -1<=l<0<h<=1
        close(l+(h-l)*u['blend'],0.)
        for r,expected in zip(u['missing_range'],[l,h]):
            close(u['zero_missing']*(1-r/u['required_missing']),expected)
        if name.startswith('fractional'):
            for lo,hi in a['restricted'][name.split('_')[1]].values():
                assert l<=lo<0<hi<=h
rows=list(csv.DictReader(Path('bounds.csv').read_text(encoding='utf8').splitlines()))
assert len(rows)==12
for r in rows:
    a=q[r['group']]['completion'][r['method']]
    close(float(r['lower']),a['full_range'][0]);close(float(r['upper']),a['full_range'][1])
d=read('controls');a,b,c=d['within_between_total'];close(a+b,c)
assert d['corner_ranges']['1.0'][0][0]>0 and d['corner_ranges']['1.0'][1][1]<0
assert d['corner_ranges']['0.5'][2][1]<0<d['corner_ranges']['1.0'][2][1]
assert json.loads(Path('index.html').read_text(encoding='utf8').split('id="data">')[1].split('</script>')[0])==q
print('PASS 5 version entries, 3 groups, 12 ranges, controls, sensitivity slider and embedded results.')
