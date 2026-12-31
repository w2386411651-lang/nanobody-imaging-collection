"""Offline reproduction and independent numerical checks. Run from the extracted folder."""
import sys,hashlib,tempfile,subprocess,shutil,re
from collections import defaultdict
from analysis import *
def same(a,b):
 if isinstance(a,dict):
  assert a.keys()==b.keys()
  for k in a:same(a[k],b[k])
 elif isinstance(a,(list,tuple)):
  assert len(a)==len(b)
  for v,w in zip(a,b):same(v,w)
 elif isinstance(a,float):assert isclose(a,b,abs_tol=1e-9,rel_tol=1e-10)
 else:assert a==b
def table(p):
 with open(p,encoding='utf8')as f:return list(csv.reader(f))
def checks():
 if Path('SHA256SUMS.txt').is_file():
  for l in Path('SHA256SUMS.txt').read_text('utf8').splitlines():
   h,name=l.split('  ',1)
   assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==h,name
 addmore()
 rows=read('pairs')
 assert len(rows)==98 and len(read('additional'))==588 and len(read('readings'))==7339
 a=json.loads(Path('primary.json').read_bytes());b=json.loads(Path('results.json').read_bytes())
 for key,n,m in [('B7aD',35,12),('B7aL',31,12)]:
  v=[x for x in rows if x['day7']==key]
  assert [sum(float(x['lower7'])>float(x['upper3'])for x in v if x['set']==k)for k in ['original','extra']]==[n,m]
  same(max(float(x['lower7'])/float(x['upper3'])for x in v),{'B7aD':1.128258051677774,'B7aL':1.0652001431752196}[key])
 # Independently enumerate each inequality, without edge compression.
 for name,doses in [('print',[3.1,6.3,13]),('strict',[3.125,6.25,12.5]),('loose',[3.05,6.35,13.5])]:
  panel=relaxed(doses)
  for p in [None,1]:
   l,h=0,inf
   for seq in panel.values():
    for j,v,y,_,n in seq:
     for i,x,_,u,k in seq:
      if y<=u:continue
      factor=(x/v)*(y/u if p else 1)
      if j>i:l=max(l,factor)
      if j<i:h=min(h,1/factor)
   z=b['scenarios'][name+'/'+str(p)]
   same([l,h],[z['bounds']['lo'],z['bounds']['hi']])
   # Solve the quadratic directly, independently of the bisection code.
   A=1-l;B=59+67*l;C=450-1050*l
   w= -2*C/(B+(B*B-4*A*C)**.5)
   same(w,z['threshold']['w'])
 same(a['A']['hull']['fewest'],[-5]);same(sorted(a['A']['pdf']['fewest']),[-7,-6,-5])
 assert a['timing']['1']['s']==1
 sets=defaultdict(list)
 for v in read('witness'):
  n,d,k=v['case'],int(v['offset']),v['key'];t='037'.index(k[1])
  x,y,c,l,u=[float(v[s])for s in ('input','signal','calibrated','lower','upper')]
  same((l,u),intervals(k,d))
  if n=='all_B':f=b['all_B']
  elif n.startswith('all_B_'):f=b['scenarios']['all_B/'+n[6:].replace('_','/')]
  elif n.startswith('A_'):f=a['grid']['hull/A/0/0/'+n[2:]]['common']
  else:
   label,suffix=n.split('_');f=b['scenarios'][label][{'vertical':'fixed','horizontal':'horizontal','gain':'fit'}[suffix]]
  assert l/f['s']-1e-8<=c<=u*f['s']+1e-8
  same(c,y*f['g'][t])
  sets[n,d,k[2]].append((x,y))
 for (n,d,k),seq in sets.items():
  for x,y in seq:
   for v,z in seq:
    if x<=v:assert y<=z+1e-8
    if x<=v and 'None'not in n:assert y*v+1e-7>=z*x
 assert sum(len(s)for (n,d,k),s in sets.items()if n=='all_B')==516
 html=Path('index.html').read_text('utf8')
 app=json.loads(re.search(r'const data=(.*);',html).group(1))
 for name,doses in [('print',[3.1,6.3,13]),('strict',[3.125,6.25,12.5]),('loose',[3.05,6.35,13.5])]:
  edges=compress(relaxed(doses))
  same(app[name],[[t,exp(-b)]for j,i,t,b,w in edges if (j,i)==(2,1)])
  for p in [None,1]:
   for m in range(1601):
    w=m/1000;r=(9+w)*(50+w)/((25-w)*(42-w))
    lo=max(y/(max(1,t*r)**(p or 0)) for t,y in app[name]if p or t*r<=1+1e-12)
    hi=min([exp(b)*(max(1,t/r)**(p or 0))for j,i,t,b,_ in edges if (j,i)==(1,2)and (p or t/r<=1+1e-12)]+[inf])
    assert hi>=max(1.,lo)
 assert [v[0] for v in app['read']]==alloff+more
 for d,l,u,m,n,v,w in app['read']:
  same([l,u],intervals('B3aL',d));same([m,n],intervals('B7aD',d))
  same([v,w],[bands['png',k,d,220,2][2:]for k in ('B3aL','B7aD')])
 print('Independent inequalities, quadratic roots, witnesses, 49 sections and 9606 slider settings OK',flush=True)
def rebuild(dest):
 for name in ['model.py','analysis.py','additional.csv','readings.csv']:shutil.copyfile(name,dest/name)
 subprocess.run([sys.executable,'-B','analysis.py'],cwd=dest,check=True)
 for f in ['primary.json','results.json']:same(json.loads(Path(f).read_bytes()),json.loads((dest/f).read_bytes()))
 for f in ['pairs.csv','witness.csv']:
  a,c=table(f),table(dest/f)
  assert len(a)==len(c)
  for x,y in zip(a,c):
   assert len(x)==len(y)
   for u,v in zip(x,y):
    if u!=v:same(float(u),float(v))
 print('Full numerical reproduction OK',flush=True)
def pixels(dest):
 import extra,extract
 src=extract.ref()
 pdf=next((k for k in [src/'inputs/article.pdf',Path('../nanobody_independent_20261228/inputs/article.pdf')]if k.is_file()),None)
 (dest/'inputs').mkdir(exist_ok=True)
 shutil.copyfile(src/'inputs/mdpi.png',dest/'inputs/mdpi.png')
 def call(script):subprocess.run([sys.executable,'-B',str((src/script).resolve())],cwd=dest,check=True)
 call('hd_extract.py')
 assert table(src/'hd.csv')==table(dest/'hd.csv')
 if pdf:
  shutil.copyfile(pdf,dest/'inputs/article.pdf');call('extract.py')
  for f in ['axes.csv','bands.csv']:assert table(src/f)==table(dest/f)
 else:print('Optional source PDF absent. Using included PDF line tables.',flush=True)
 extract.write(dest/'fresh.csv')
 assert table('readings.csv')==table(dest/'fresh.csv')
 extra.write(dest/'more.csv',pdf)
 assert [r for r in table('additional.csv')if pdf or r[0]!='pdf']==table(dest/'more.csv')
 print('Image re-extraction OK',flush=True)
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Run without -O.')
 checks()
 with tempfile.TemporaryDirectory()as tmp:
  rebuild(Path(tmp))
  if '--images'in sys.argv:pixels(Path(tmp))
