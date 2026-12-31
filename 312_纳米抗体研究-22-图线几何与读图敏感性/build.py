from pathlib import Path
import json,csv,math
from decimal import Decimal,ROUND_CEILING
def read(f):return json.loads(Path(f).read_bytes())
b=read('bounds.json');m=read('masks_bounds.json');src=read('source/all.json')
label={'ben_A':'流式 1A','ben_B':'流式 1B','ben_C':'流式 1C','c1r_A':'C1r 6A','c1r_B':'C1r 6B','FcRn_A':'FcRn 3A','FcRn_B':'FcRn 3B','met_human':'Met 人源','met_LS1':'Met LS1'}
rows='';data={}
def rounded(x):return str(Decimal(str(x)).quantize(Decimal('.001'),rounding=ROUND_CEILING))
p={v['id']:v for v in csv.DictReader(open('panels.csv'))}
for group in ['SPR','BLI','FcRn','c1r','S10','ben','met']:
 for j,k in enumerate(q for q in b if q.startswith(group)):
  v=p[k];units='点'if v['units']=='pt'else '像素'
  name=label.get(k,k.replace('_',' '))
  if v['primary_unit']=='fit':stat='两者'
  elif v['primary_hill']=='fit':stat='<b>仅自由</b>'
  else:stat='<span class="alert">均排除</span>'
  x=src[k];a=b[k]['hill']
  ids=sorted({i for cut in a['proof']['cuts']for i,side in cut['endpoints']})
  data[k]=dict(x=x['x'],y=x['y'],label=name,ids=ids,units=units,lo=a['lo'],hi=a['hi'])
  rows+='<tr'+(' class="sep"'if j==0 else '')+f'><td>{name}</td><td class="narrow">{v["n"]}</td><td>{v["e"]} {units}</td><td>{rounded(a["hi"])}</td><td>{rounded(b[k]["unit"]["hi"])}</td><td>{stat}</td></tr>\n'
X=lambda t:round(116+(t-1.5)*330,3)
fig=['<svg class="fig" viewBox="0 0 690 341" role="img" aria-label="图1C的12种读线设置，固定斜率所需误差均大于自由斜率。"><rect width="690" height="341" fill="#f4f7f6" rx="4"/>',
'<circle cx="24" cy="20" r="5" fill="#007363"/><text x="37" y="25" font-size="14" fill="#16474a">自由 h</text><rect x="122" y="15" width="10" height="10" fill="#9e471c"/><text x="142" y="25" font-size="14" fill="#603826">固定 h=1</text><path d="M246 20h32" stroke="#1d3846" stroke-dasharray="4,3" stroke-width="2"/><text x="286" y="25" font-size="14" fill="#2b4553">每轴余量</text><text x="652" y="25" font-size="14" text-anchor="end" fill="#38575c">单位　像素</text>']
for tick in range(15,32,2):
 x=X(tick/10)
 fig.append(f'<path d="M{x} 40V309" stroke="#d1dede"/><text x="{x}" y="330" font-size="13" fill="#304f51" text-anchor="middle">{tick/10:.1f}</text>')
mvals=[]
for key,obj in m.items():
 if not key.startswith('ben_C_')or key.endswith('all'):continue
 tag=key[6:].replace('_',' / ')
 vals=[obj[j][side]for j in ('hill','unit')for side in ('lo','hi')]
 i=len(mvals);mvals.append(vals)
 y=51+i*21+(i//3)*6
 if key=='ben_C_210_8':
  fig.append(f'<rect x="8" y="{y-10}" width="662" height="20" fill="#d8ebe7"/>')
  tag+='  主'
 a,c=X(vals[1]),X(vals[3])
 fig.append(f'<text x="15" y="{y+5}" font-size="14" fill="#193a46">{tag}</text><path d="M{a} {y}H{c}" stroke="#9bb7b5" stroke-width="2"/><circle cx="{a}" cy="{y}" r="5" fill="#007363"/><rect x="{c-5}" y="{y-5}" width="10" height="10" fill="#9e471c"/>')
fig.append(f'<line id="rule" x1="{X(2)}" x2="{X(2)}" y1="38" y2="310" stroke="#1d3846" stroke-width="1.7" stroke-dasharray="5,4"/></svg>')
page=Path('layout.html').read_text(encoding='utf8')
for k,v in dict(ROWS=rows,DATA=json.dumps(data,separators=(',',':'),ensure_ascii=False),FIG=''.join(fig),MASK=json.dumps(mvals)).items():
 assert page.count('%%'+k+'%%')==1
 page=page.replace('%%'+k+'%%',v)
assert len(data)==22 and len(mvals)==12
Path('index.html').write_bytes(page.encode('utf8'))
