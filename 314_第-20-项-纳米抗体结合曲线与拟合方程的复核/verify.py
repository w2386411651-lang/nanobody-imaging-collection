"""Second numerical implementation. Reads the original XML ranges, not prepared fit inputs."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path('../../.research-deps').resolve()))
import re,hashlib,zipfile,csv,json
import xml.etree.ElementTree as ET
import numpy as np
from scipy.optimize import minimize
from scipy.optimize._numdiff import approx_derivative
from scipy.special import expit
def csv_rows(file):
 with open(file+'.csv',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
file=next(Path('source').glob('*45419*.xlsx'))
with zipfile.ZipFile(file)as z:
 raw=z.read('xl/worksheets/sheet2.xml')
 assert b'AR3:AS3'in raw and b'AT3:AV3'in raw
 val={}
 for _,row in ET.iterparse(__import__('io').BytesIO(raw)):
  if row.tag.endswith('}row'):
   r=int(row.attrib['r'])
   if r>12:break
   if r>=4:
    for c in row:
     t=c.findtext('{*}v')
     if t is not None:val[c.attrib['r']]=float(t)
assert val['EQ9']==.04096 and val['FA11']==.16 and 'EY7' not in val
layout=[('1','EQ ER ES ET',12,2.37,.22),('5','EV EW EX EY',10,.57,.02),('6','FA FB FC FD',11,.84,.05),('7','FF FG FH FI',12,.22,.01),('13','FK FL FM FN',10,.53,.01)]
fits=csv_rows('fit_comparisons');geo=json.loads(Path('geometry.json').read_bytes())
dots=csv_rows('markers');assert len(dots)==40 and len(set(i['cell']for i in dots))==40
for d in dots:
 assert abs(float(d['dx_pt']))<.071 and abs(float(d['dy_pt']))<.067
for n,cols,end,mid,err in layout:
 x,*ys=cols.split()
 pairs=[(val[x+str(r)],val[t+str(r)])for r in range(4,end+1) for t in ys if t+str(r)in val]
 X,Y=np.array(pairs).T
 for free in (False,True):
  def pred(p):
   a,k,*v=p;h=v[0] if v else 1.
   return a/(1+(k/X)**h)
  def full(q):
   k,*v=np.exp(q);p=np.array([1.,k]+v);unit=pred(p)
   p[0]=(unit@Y)/(unit@unit)
   return p
  def loss(q):return np.sum((pred(full(q))-Y)**2)
  ans=min((minimize(loss,np.log([np.median(X)]+([s]if free else [])),method='Nelder-Mead',options={'maxiter':2000,'xatol':1e-10,'fatol':1e-12})for s in [.7,1.5,3]),key=lambda r:r.fun)
  p=full(ans.x);J=approx_derivative(pred,p)
  se=np.linalg.norm(np.linalg.pinv(J)[1])*np.sqrt(ans.fun/(len(Y)-len(p)))
  assert ans.success and (round(p[1],2)==mid)==free and (round(se,2)==err)==free
  line=next(r for r in fits if r['nAb']==n and r['case']=='listed'and r['free']==str(free))
  assert abs(float(line['midpoint'])-p[1])<.00001 and abs(float(line['se'])-se)<.00001
  # Recheck line cover at fixed drawn scale using a different representation.
  g=geo[n];xv,yv=np.array(g['sample']).T
  def check(e):
   factor=10**(e/g['xtick'])
   y=lambda x:p[0]/(1+(p[1]/x)**(p[2]if free else 1))
   return (max((y(xv/factor)-yv).max(),(yv-y(xv*factor)).max())*g['yscale']<=e)
  assert check(.07)==free
  print(n,free,'K and SE',round(p[1],7),round(se,7),'fit within 0.07 pt',check(.07))
assert sum(len(geo[n]['sample'])for n in geo)==2534
assert len(csv_rows('trace_summary'))==44 and len(csv_rows('trace_errors'))==175
assert all(g['test']['0.7']==(k=='1') and g['test']['1.4']==(k=='1')for k,g in geo.items())
print('PASS XML, fits, errors, vertices and markers')
