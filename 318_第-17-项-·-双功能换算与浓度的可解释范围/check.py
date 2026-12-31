"""Run offline from this folder with Python 3.11+. Does not change the files."""
from readouts import *
from shapes import curves
from balance import full
from transfer import transfer
from optical import optical
from hashlib import sha256
import re
def same(a,b,key=''):
 if isinstance(a,dict):
  assert sorted(a)==sorted(b),key
  for k in a:same(a[k],b[k],key+'/'+str(k))
 elif isinstance(a,list):
  assert len(a)==len(b),key
  for i,(x,y)in enumerate(zip(a,b)):same(x,y,key+str(i))
 elif isinstance(a,float):assert abs(a-b)<1e-10,key
 else:assert a==b,key
def check():
 if Path('SHA256SUMS.txt').exists():
  for s in Path('SHA256SUMS.txt').read_text('utf8').splitlines():
   digest,name=s.split('  ',1)
   assert sha256(Path(name).read_bytes()).hexdigest()==digest,name
 out={}
 for key,fn in [('paired',dual),('references',methods),('shapes',curves),('balance',full),('optical',optical),('transfer',transfer)]:
  expected=json.loads(Path(key+'.json').read_text('utf8'))
  result=json.loads(json.dumps(fn(),default=float))
  same(expected,result,key);out[key]=result
  print(key,'OK')
 a=out['paired'];b=out['balance'];t=out['transfer'];s=out['shapes']
 html=Path('index.html').read_text('utf8')
 lines=json.loads(re.search(r'const values=(.*);',html).group(1))
 steps=json.loads(re.search(r'const steps=(.*);',html).group(1))
 assert all(x=={k:y[k]for k in x}for x,y in zip(lines,data('dual')))and len(lines)==12
 assert a['sum3']['3']==100 and a['sum3']['8']==103.1
 assert a['6_no38']['order']['n_opposites']==14
 for ix,k in enumerate(['2','6']):
  v=a[k+'_all']
  assert v['order']['n_opposites']==[24,22][ix]
  assert v['order']['trim']['0']['remove']==5
  assert v['proportional']['5']['remove']==[3,4][ix]
  assert v['order']['scale']<1.05<min(v['loo'].values())
  assert min(s[k]['inverse_pinned']['loo'].values())>1.05
  assert max(max(z) for z in v['order']['witness'].values())<1
  same(steps[ix],[[j['R_max'],j['H_min'],j['pair']]for j in t['frontier_'+k]])
  for pct,j in t['curve_'+k].items():
   assert abs(j['s']-max([1]+[w for g,w,q in steps[ix]if g>=1+float(pct)/100]))<1e-11
 assert abs(t['curve_6']['2']['s']-sqrt(73.55/56.65))<1e-12
 assert a['interaction']['profile']['5']['remove']==1
 for k,v in b['cases'].items():
  assert v['fixed']['H'] and not v['fixed']['R'] and not v['extra_round']
  assert v['post']['compatible']and v['time']['compatible']
  assert [u for u,p in v['loo'].items()if p]==['0']
  for group in ('post','time'):
   val=v[group]
   for label,r in val['witness'].items():
    m=b['bands'][label]
    for q in ['R','H']:assert m[q][0]<=r[q]<=m[q][1]
    c=m['C']if k.startswith('C_')else [1,1];p=m.get(k.split('_')[1],[1,1])
    assert c[0]*p[0]-1e-10<=r['Q']<=c[1]*p[1]+1e-10
 assert abs(b['cases']['C_M']['s_min']-sqrt(b['checks']['43.3']['minCM']/b['checks']['43.3']['maxR']))<1e-8
 old=Path('../06_link/results.json')
 if not old.exists():old=Path('../nanobody_link_20261227/results.json')
 if old.exists():same(json.loads(old.read_text('utf8'))['pooled']['4']['all']['joint'][0],out['optical']['prior_q'])
 print('Witnesses, thresholds and embedded data OK')
if __name__=='__main__':check()
