from verify_widen import read,F,json,Path
import csv,io
layout=Path('layout.html').read_text(encoding='utf8')
src=read('source/published')|read('source/extra')
drop=read('drop');w=read('widen');lock=read('locked');m=read('metric_audit')
s=read('aligned');p=read('panels');counts=read('panel_alignments')
labels=['DN13-DN1','DN13','DN13-DN1','DN13-DN1-d2','DN13','阳性细胞比例']
rows=[];f=io.StringIO();writer=csv.writer(f)
writer.writerow(['系列','每行读数','行数','纯单条最少放宽','允许混合最少放宽','全保留扩大下界','全保留扩大上界','放宽一行扩大上界','放宽两行扩大上界','均值扫描千分单位','原序翻转分子','分母','最低分子','最高分子'])
for j,(name,z) in enumerate(drop.items()):
 b=w.get(name,[])
 lo=float(F(b[0]['lo']))if b else 0
 hi=[float(F(t['hi']))for t in b]+[0]*3
 t=p[name];hist=list(map(int,t['all']if 'all'in t else counts[name]['hist']if name in counts else [5]))
 n=z['minimal'];q=z['single_minimal']
 if j<6:
  rows.append(f'<tr><td>{name if j<5 else "C1–5"}</td><td>{labels[j]}</td><td>{len(src[name])}</td><td>{q}</td><td><b>{n}</b></td><td>{hi[0]:.3f}</td></tr>')
 writer.writerow([name,t['n'],len(src[name]),q,n,lo,*hi[:3],t['score'],t['count'],2**t['n'],min(hist),max(hist)])
Path('overview.csv').write_bytes(f.getvalue().encode('utf-8-sig'))
signs=[]
for key,i,j in zip(s['order'],s['G1']['as_is'],s['G2']['as_is']):
 hit='<b>达到</b>' if i+j>=s['cut']else '低于'
 signs.append(f'<tr><td>{"　".join(key).replace("-","−")}</td><td>{i:,}</td><td>{j:,}</td><td>{hit}</td></tr>')
def info(sol):
 a,*terms=map(F,sol['curve'])
 keep=sol['keep']if 'keep'in sol else [i for i in range(8)if i not in sol['omit']]
 out=[];names=[]
 for i,(v,_,r)in enumerate(src['E2']):
  x=F(v);name=f'{float(x):g}';om=i not in keep
  if om:names.append(name)
  y=float(a+sum(A*x/(x+k)for A,k in zip(terms[::2],terms[1::2])))
  out.append([name,[float(F(z))for z in r],y,om])
 return dict(omit='、'.join(names),points=out,delta=float(F(sol.get('hi','0'))))
data=[info(v)for v in w['E2']+[lock[0],drop['E2']['solutions'][0],lock[1]]]
bars=['<svg viewBox="0 0 680 213" class="fig" role="img" aria-label="两组在有无零点时的强度对照">']
for i,key in enumerate(['G1','G2']):
 for j,tail in enumerate(['','_nozero']):
  c=m[key+tail+'_pair'];q=(c['hi']+c['lo'])/2;x=133+136*q;y=42+i*87+j*36
  color='#007366'if not j else '#628b91'
  bars.append(f'<text x="12" y="{y+15}" font-size="14" fill="#214951">{key}　{"含零点"if not j else "去零点"}</text><rect x="133" y="{y}" height="21" width="{136*q}" fill="{color}"/><text x="561" y="{y+16}" font-size="15" fill="#173541">{q:.3f}</text>')
bars.append('<path stroke="#ad5129" stroke-width="1.75" stroke-dasharray="4 3" d="M530.12 27V200"/><text x="530" y="17" font-size="14" fill="#963e1f" text-anchor="middle">单一固定方向参照　2.920</text></svg>')
for tag,val in [('rows',''.join(rows)),('signs',''.join(signs)),('info',json.dumps(data)),('bars',''.join(bars))]:
 layout=layout.replace('@@'+tag+'@@',val)
assert '@@' not in layout
Path('index.html').write_bytes(layout.encode('utf8'))
