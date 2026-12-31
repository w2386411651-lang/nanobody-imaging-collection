from pathlib import Path
import csv,json
read=lambda key:Path(key).read_text(encoding='utf8')
pl=json.loads(read('geometry.json'))
def rows(name):
 with open(name+'.csv',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
fit=rows('fit_comparisons');dots=rows('markers')
for n,v in pl.items():
 v['params']=[[float(r[k])for k in ('scale','midpoint','slope','se')]for r in fit if r['nAb']==n and r['case']=='listed']
 v['dots']=[[float(r[k])for k in ('x','avg','sd')]for r in dots if r['nAb']==n]
 v['sample']=[[round(x,8),round(y,6)]for x,y in v['sample']]
template=read('layout.html')
Path('index.html').write_text(template.replace('__JSON__',json.dumps(pl,separators=(',',':'))),encoding='utf8')
