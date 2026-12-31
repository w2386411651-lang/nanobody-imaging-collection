from pathlib import Path
from fractions import Fraction as F
import csv,json
def read(f):return json.loads(Path(f).read_bytes())
raw=read('raw.json');keys=read('exact.json');results=read('results.json')
def plot(k):
 q=raw[k];info=keys[k]
 txt='DN13–DN1'if k=='G1'else'DN13'
 pos=lambda t:248-1.9*t
 parts=[f'<svg class="fig" viewBox="0 0 690 306" role="img" aria-label="{txt} 八个浓度在三次实验中的归一化读数"><rect x="0" y="0" width="690" height="306" rx="4" fill="#f2f7f5"/><g font-size="14" fill="#244453"><text x="15" y="23" font-weight="bold">{txt}　结合响应 %</text><text text-anchor="end" x="669" y="23">橙圈为反证位置　·　绿点为实验读数</text>']
 for tick in [0,25,50,75,100]:
  y=pos(tick)
  parts.append(f'<text text-anchor="end" x="40" y="{y+5}">{tick}</text><path stroke="#c6d6d6" d="M53 {y}H671"/>')
 for i,(s,row,ys)in enumerate(q):
  x=89+77*i
  values=list(map(lambda v:float(F(v)),ys))
  a=pos(max(values));b=pos(min(values));mid=(a+b)/2
  parts.append(f'<rect x="{x-6}" width="12" class="spread" data-top="{a}" y="{a}" data-ht="{b-a}" height="{b-a}" fill="#bbdcd2"/><path d="M{x},{a}V{b}" stroke="#338977" stroke-width="3" />')
  for y in values:parts.append(f'<circle cx="{x}" cy="{pos(y)}" r="3.7" fill="#046454" stroke="#fff" stroke-width=".75"/>')
  if row in info['rows']:
   parts.append(f'<ellipse cx="{x}" cy="{mid}" rx="13" ry="{max(12,11+(b-a)/2)}" fill="none" stroke="#aa4e1d" stroke-width="2.3"/>')
  parts.append(f'<text x="{x}" y="278" text-anchor="middle">{float(F(s)):g}</text>')
 parts.append('<text x="669" y="299" text-anchor="end" fill="#4d6e71">原表浓度　nM</text></g></svg>')
 return ''.join(parts)
series=[dict(plot=plot(k),need=float(F(keys[k]['bound'][1])))for k in ['G1','G2']]
rows=''
for v in csv.DictReader(open('main.csv')):
 k=v['case']
 fmt=5 if k.startswith('BLI')else 3
 def num(tag):
  t=float(v[tag])
  return '0' if t<1e-11 else f'{t:.{fmt}f}'
 name=k.replace('_',' ')
 sep=' class="sep"' if k in ('BLI_1','S10_B_d2','G1')else ''
 rows+=f'<tr{sep}><td>{name}</td><td>{num("mono")}</td><td>{num("concave")}</td><td><b>{num("mix_hi")}</b></td><td>{num("single_hi")}</td><td>{v["positive_after_delete"]} / {v["positions"]}</td></tr>\n'
tpl=Path('layout.html').read_text(encoding='utf8')
s=tpl.replace('%%PLOT%%',series[0]['plot']).replace('%%SETS%%',json.dumps(series,ensure_ascii=False)).replace('%%ROWS%%',rows)
assert '%%'not in s
Path('index.html').write_bytes(s.encode())
