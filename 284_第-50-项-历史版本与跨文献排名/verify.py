"""Offline consistency and independent recomputation. Run with assertions."""
from shared import *
from partitions import attached
from method import bounds
from pathlib import Path
import json,subprocess,sys,io,hashlib
if not __debug__:raise RuntimeError('Assertions required.')
def check(x,y):
 assert abs(float(x)-float(y))<1.1e-11,(x,y)
def select(name,**kw):return [t for t in read(name)if all(t[k]==str(v)for k,v in kw.items())]
def get(name,**kw):
 r=select(name,**kw);assert len(r)==1,(name,kw);return r[0]
def run(n,jsonmode=True):
 v=subprocess.check_output([sys.executable,'-B','check_'+n+'.py'],text=True)
 return json.loads(v)if jsonmode else list(csv.DictReader(io.StringIO(v)))

def toy(fixed,blocks,strict):
 # Exhaust the actual assignments, with the first unused new label always next.
 res={};rows=[(i,x)for i,g in enumerate(blocks)for x in g]
 def walk(gr,i,j):
  if i==len(rows):
   key=len(gr)-len(fixed),j
   r=sum(F(x,100*n)for n,x,t in gr)
   p,q=res.get(key,(r,r));res[key]=min(p,r),max(q,r)
   return
  l,v=rows[i]
  for z,(n,x,t)in enumerate(gr+[(0,0,None)]):
   if strict and t!=None and t!=l:continue
   walk(gr[:z]+[(n+1,x+v,l)]+gr[z+1:],i+1,j+(z<len(fixed)))
 walk([(n,x,None)for n,x in fixed],0,0)
 return res
for fixed in [[(3,-14),(2,3)],[(1,5)],[(2,8),(1,-5),(3,0)]]:
 for blocks in [[[3,-10,9],[-17,5]],[[5,5],[-8,-8]],[[3],[0]]]:
  for strict in (True,False):
   assert toy(fixed,blocks,strict)==bounds(fixed,blocks,strict)
assert len(set(t['row']for t in data))==len(data)==83
assert sum(t['first']!=t['final']for t in data)==83
assert sum(t['printed']!=t['jan']for t in data)==63
v=[t['jan']for t in data]
assert Counter(v)==Counter(t['printed']for t in data)
for i in [21,42,63]:v.insert(i-1,v.pop(80+([21,42,63].index(i))))
assert v==[t['printed']for t in data]
assert all(min(loss(t,m)for t in data)>1 for m in models)
for t in read('six_match'):assert int(t['within_0_005'])==0
for m,y in zip(('ESM_650M','ESM_3B','ESM_15B'),(.25,.58,.67)):
 assert round(float(get('six',column=m)['Pearson_squared']),2)==y
g=run('groups')
for m,x in g['scores'].items():
 for w in ['row','group']:check(get('scores',scope='doi',weight=w,model=m)['MAE'],x[w+'_MAE'])
 t=get('scores',scope='multi',weight='group',model=m)
 for a,b in zip(['MSE','center','within'],['group_MSE','mean_squared_group_bias','mean_within_variance']):check(t[a],x['multi_'+b])
for k,q in g['comparisons'].items():
 a,b=k.split('-');r=get('comparisons',left=a,right=b);u=get('subsets',left=a,right=b,kept=13)
 check(q['group_MAE_difference'],r['delta']);check(q['sign_flip']['absolute_at_least'],r['flips'])
 check(q['leave_one_group_out_min'],u['low']);check(q['leave_one_group_out_max'],u['high'])
assert sum(int(x['count'])for x in select('subsets',left='first'))==16383
assert get('subsets',left='first',kept=8)['neg']=='1'
assert all(float(z['low'])>0 for z in select('subsets',left='first')if int(z['kept'])>=9)
for code,ref in zip(('others_line','others_location'),(5.391840012761,5.401661835324)):check(get('controls',scope='doi',version=code)['MAE'],ref)
check(get('rank_diffs',scope='multi',left='first')['delta'],-.184480182548)
check(get('rank_diffs',scope='morepairs',left='first')['loo_max'],-.038209214296)
print('Passed numeric identities, exhaustive toy checks, score and sign checks.',flush=True)
z=run('partitions')
for mode,name in [('lab','U2_only'),('separate','within_U_labels')]:
 for n,u in z[name]['by_total_groups'].items():
  for a,b in pairs[:3]:
   x=get('partitions',left=a,right=b,assumption=mode,total_groups=n);q=u[a+'-'+b]
   check(x['low'],q['min']);check(x['high'],q['max'])
 assert z[name]['overall']['final-jan']['negative']==(13 if mode=='lab'else 182)
s=run('attach',False)
assert len(s)==14 and sum(int(t['shapes'])for t in s)==1509641
for t in s:
 for a,b in pairs[:2]:
  g=get('partitions',left=a,right=b,assumption='attach',new_groups=t['k'])
  for k,y in [('low','min'),('high','max')]:check(g[k],t[a+'_minus_'+b+'_'+y])
for t in select('partitions',assumption='attach'):
 u=select('attachment',left=t['left'],right=t['right'],new_groups=t['new_groups'])
 for k,op in [('low',min),('high',max)]:check(t[k],op(float(q[k])for q in u))
z=run('method');assert z['groupings']==1898309499
for a,b in pairs[:2]:
 u=select('method',left=a,right=b,rule='method')
 for i,(k,op) in enumerate([('low',min),('high',max)]):check(op(float(t[k])for t in u),z[a+'_minus_'+b][i])
for j,v in enumerate(z['min_first_minus_final_by_attached_0_to_13']):
 check(v,min(float(t['low'])for t in select('method',left='first',rule='method',members_attached=j)))
assert min(float(t['low'])for t in select('method',left='first',rule='method_label'))>.0868
print('Passed 877 and 21925 partitions, 1509641 allocation shapes, and method check.',flush=True)
if Path('SHA256SUMS.txt').is_file():
 for line in Path('SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
  sha,f=line.split('  ',1);assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==sha,f
 print('Passed SHA-256 manifest.')
