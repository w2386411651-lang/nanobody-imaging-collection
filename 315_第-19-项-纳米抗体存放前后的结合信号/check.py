"""Offline audit. python -B check.py [--images] [--lp]."""
from analysis import *
from contrast import read,history,broad,tab
import hashlib,re,sys,tempfile,shutil,subprocess,os
def same(x,y):
 if isinstance(x,dict):
  assert set(x)==set(y)
  for k in x:same(x[k],y[k])
 elif isinstance(x,(list,tuple)):
  assert len(x)==len(y)
  for a,b in zip(x,y):same(a,b)
 elif isinstance(x,float):assert isclose(x,y,abs_tol=1e-8,rel_tol=1e-9),(x,y)
 else:assert x==y,(x,y)
def manifest():
 if Path('SHA256SUMS.txt').is_file():
  for line in Path('SHA256SUMS.txt').read_text('utf8').splitlines():
   h,n=line.split('  ',1)
   assert hashlib.sha256(Path(n).read_bytes()).hexdigest()==h,n
def checks():
 manifest()
 assert len(raw)==2772 and len(read('readings.csv'))==693
 data=json.loads(Path('analysis.json').read_bytes())
 assert [data['primary'][k]['free_permutations'] for k in '123']==[0,0,0]
 assert all(w['affine']['s']>1 for k in '123' for w in data['primary'][k]['age']['leave_out'])
 assert [len(v)for v in data['sensitivity']['2.5/32/3']['affine_fail']]==[13,13,14]
 r=read('reversals.csv');assert len(r)==57
 same([sum(int(row['early_higher'])==a and int(row['late_higher'])==b for row in r)for a,b in [(1,2),(1,3),(2,3)]],[15,41,1])
 # Direct lower bound using the second curve without any scale fit
 for e in (2.5,6.5):
  v=[unit(n,100,2,e)for n in ['P1','P3','L1','L3']]
  assert v[0][0]>v[1][1]and v[2][1]<v[3][0]
  same(v[0][0]/v[1][1]*v[3][0]/v[2][1],1.1978862357596143 if e==2.5 else 1.1400736531111053)
 # Independent ordered-signal witnesses
 fits=read('witness.csv');assert len(fits)==588
 summary=json.loads(Path('compact.json').read_bytes())
 for case in ('full','held'):
  c=summary[case]['hinge']['coeff']
  count=0;worst=1;prev={}
  for rec in fits:
   if rec['case']!=case:continue
   i,t,k=map(int,[rec['group'],rec['seconds'],rec['rank']])
   x,y,m=map(float,[rec['x'],rec['y'],rec['factor']])
   assert x>0 and y>0;same(y/x,m)
   same(m,exp(sum(c[z]for z in ([i-2,k+1]if i>1 else [k+1]))+c[9+int(t>120)]*(t-120)/100))
   a,b=unit('P'+str(i),t,k);d,h=unit('L'+str(i),t,k)
   hld=t in [80,110,125,150,300,500,700]
   s=sqrt(max(1,d/(m*b),a*m/h))
   cap=1 if case=='full'else summary[case]['hinge']['test_s']
   assert a/cap-1e-8<=x<=b*cap+1e-8 and d/cap-1e-8<=y<=h*cap+1e-8
   if k<7:
    u,v=prev[i,t];assert x>=u-1e-9 and y>=v-1e-9
   prev[i,t]=x,y
   if hld:
    count+=s<=1+1e-8;worst=max(worst,s)
   else:assert s<1+1e-8
  assert count==(140 if case=='held'else 147)
  same(worst,1.00927542 if case=='held'else 1.)
 html=Path('index.html').read_text('utf8');app=json.loads(re.search(r'const src=(.*);',html).group(1))
 assert times==app['times']
 for n,q in ax.items():
  same([q[a]for a in ('x0','xu','y0','yu')],app['axes'][n])
  same([[list(raw[n,str(t),k,32,3])for k in range(1,8)]for t in times],app['bands'][n])
 print('Manifest, ratios, 588 constructed pairs and interactive data verified',flush=True)
def reproduce(dest):
 for f in ['analysis.py','model.py','contrast.py','contrast.csv','dual.csv','axes.json','bands.csv','compact.json']:
  shutil.copyfile(f,dest/f)
 for name in ['analysis.py','contrast.py']:
  subprocess.run([sys.executable,'-B',name],check=True,cwd=dest)
 for f in ['analysis.json','contrast.json']:
  same(json.loads(Path(f).read_bytes()),json.loads((dest/f).read_bytes()))
 for f in ['readings.csv','reversals.csv','witness.csv']:
  d=read(f);p=read(dest/f);assert len(d)==len(p)
  for x,y in zip(d,p):
   for k in x:
    if x[k]!=y[k]:same(float(x[k]),float(y[k]))
 print('Primary and comparison tables regenerated',flush=True)
def images(dest):
 import extract
 from zipfile import ZipFile
 from io import BytesIO
 from pypdf import PdfReader
 extract.write(dest)
 same(json.loads(Path('axes.json').read_bytes()),json.loads((dest/'axes.json').read_bytes()))
 assert Path('bands.csv').read_bytes()==(dest/'bands.csv').read_bytes()
 with ZipFile('inputs/suppl.zip')as z:
  p=PdfReader(BytesIO(z.read(z.namelist()[0])))
  assert p.pages[0].images[2].data==Path('inputs/s3.jpg').read_bytes()
 print('Recovered 2772 figure bands, 7 axes and embedded supplementary image',flush=True)
def lincheck():
 from compact import extended
 stored=json.loads(Path('compact.json').read_bytes());d=extended()
 for k in ['full','after','held']:
  for v,z in d[k].items():
   same(z['s'],stored[k][v]['s'])
   assert z['rank']==z['parameters']
 same(d['extra'],stored['extra'])
 print('Primal and dual, factor ranges and 147 held-out worst cases verified',flush=True)
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Assertions required.')
 checks()
 with tempfile.TemporaryDirectory()as td:
  dest=Path(td)
  reproduce(dest)
  if '--images'in sys.argv:images(dest)
  if '--lp'in sys.argv:lincheck()
