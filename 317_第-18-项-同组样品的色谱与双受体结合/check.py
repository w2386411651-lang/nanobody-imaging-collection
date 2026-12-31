"""Offline numerical and manifest checks. --images also re-extracts the available source figures."""
from pathlib import Path
import csv,json,hashlib,sys,subprocess,tempfile,shutil,re
from compare import countdata
from response import full,read,rows
from shape import analyze,get
from gain import run
from alternatives import alt
def equal(a,b):
 if isinstance(a,dict):
  assert set(a)==set(b)
  for k in a:equal(a[k],b[k])
 elif isinstance(a,(list,tuple)):
  assert len(a)==len(b)
  for x,y in zip(a,b):equal(x,y)
 elif isinstance(a,float):assert abs(a-b)<1e-8
 else:assert a==b
def verify():
 if Path('SHA256SUMS.txt').exists():
  for l in Path('SHA256SUMS.txt').read_text(encoding='utf8').splitlines():
   h,name=l.split('  ',1)
   assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==h,name
 data={}
 for name,f in [('counts',countdata),('response',full),('shape',analyze),('gain',run),('alternatives',alt)]:
  data[name]=f()
  equal(data[name],json.loads(Path(name+'.json').read_text(encoding='utf8')))
  print(name,'OK')
 page=Path('index.html').read_text('utf8')
 embedded=json.loads(re.search('const data=(.*);',page).group(1))
 for source,known in [('pdf',1.05698151),('png',1.05953970)]:
  z=data['gain'][source];s=z['scale'];p=data['shape'][source]
  equal(embedded[source],[p['main']['A7']['g_lo'],p['main']['A7']['g_hi'],p['counter']['p']])
  assert abs(s-known)<1e-7 and 1.05<s<1.06
  assert {k for k,v in z['leave_one_out'].items()if v<=1+1e-9}=={'A0bU','A7bE'}
  n=0
  for pts in z['points'].values():
   prev=0
   for m in pts:
    lo,hi=get(m['tag'],source,220,4);g=z['gains'][m['k']]
    assert lo/s-1e-8<=m['f']*g<=hi*s+1e-8 and m['f']>=prev
    prev=m['f'];n+=1
  assert n==11
  wt=p['counter']
  for endpoint in ('alpha','beta'):
   kn=wt[endpoint]['knots']
   for t in kn:
    lo,hi=get(t['label'],source,220,4)
    assert lo-1e-8<=t['y']<=hi+1e-8
   for a in kn:
    for b in kn:
     if a['x']<b['x']:assert a['y']<=b['y']<=a['y']*(b['x']/a['x'])**wt['p']+1e-7
 for what in ('relax','separate','rank7_bound'):
  for vals in data['alternatives'][what].values():
   for v in vals:
    l,h=read(v['row'],0,6 if what=='relax'else 4)
    if what=='rank7_bound'and v['row']in ('A7bE','A3bE'):l=0
    assert l-1e-8<=v['observed']<=h+1e-8
 assert len(rows('axes'))==12 and len(rows('bands'))==6970 and len(rows('hd'))==78
 assert all(data['counts'][k+'1']['proportional']['at5']for k in ('Choi','Pruszynski','EGFR'))
 print('All selected bands and witness curves verified.')
def images():
 for script,files,outputs in [('hd_extract.py','inputs/mdpi.png',['hd.csv']),('extract.py','inputs/article.pdf',['axes.csv','bands.csv'])]:
  if not Path(files).exists():
   print(files,'not supplied, skipped');continue
  with tempfile.TemporaryDirectory(dir='.')as d:
   dest=Path(d);(dest/'inputs').mkdir()
   shutil.copyfile(files,dest/files)
   subprocess.run([sys.executable,'-B',str(Path(script).resolve())],cwd=dest,check=True)
   for name in outputs:
    assert (dest/name).read_bytes()==Path(name).read_bytes(),name
    print(name,'identical')
if __name__=='__main__':
 verify()
 if '--images' in sys.argv:images()
