"""Standard library only. Independent checks for the reported secondary contrasts."""
from verify import read,Panel,number,F,Decimal,check
import json,sys
from pathlib import Path
if not __debug__:sys.exit('Do not use -O or -OO')
def dump(path,o):
 Path(path).write_text(json.dumps(o,indent=2,allow_nan=False)+'\n',encoding='utf8')
def verdict(data,r):
 p=Panel(data)
 if list(r)==['yes']:
  p.upper('hill',F(2),r['yes'])
  return True
 assert list(r)==['no']
 p.lower('hill',F(2),r['no'])
 return False
def replace(d,i,y):
 v=d['y'].copy();v[i]=y
 return dict(d,y=v)
def mono(d,m):
 # Check an approximate monotone infimum by a lower pair and ordered sweep at upper.
 p=Panel(d)
 v=number(m['infimum'])
 err=F(1,10**11)
 amin=0 if p.s else max(0,-min(p.x))
 if v>amin+err:
  i,j=m['pair']
  assert min(p.x[j]-p.x[i],p.y[i]-p.y[j])>=2*(v-err)
 r=v+err
 assert r>amin and p.x==sorted(p.x)
 i=0;lower=None
 for j,x in enumerate(p.x):
  while i<p.n and p.x[i]+r<=x-r:
   y=p.y[i]-r
   lower=y if lower is None else max(lower,y)
   i+=1
  assert lower is None or lower<p.y[j]+r
def check_main():
 data=read('source/all.json');M=read('monotone.json');X=read('extra.json');B=read('bounds.json')
 assert data.keys()==M.keys()==X.keys()==B.keys()
 grid={F(i,40)for i in range(10,140)}
 fits=[]
 for k,v in data.items():
  mono(v,M[k])
  e=number(v['e']);panel=Panel(v);r=X[k]['main'];b=B[k]['hill']
  assert min(map(number,[b['lo'],B[k]['unit']['lo']]))>number(M[k]['origin'])
  if 'witness'in r:
   assert number(r['witness']['h'])in grid and e>=number(b['hi'])
   panel.upper('hill',e,r['witness'])
   fits.append(k)
  else:
   assert r==dict(excluded_by_continuous_bound=True)and e<number(b['lo'])
   panel.lower('hill',number(b['lo']),b['proof'])
 return fits
def check_scale(m):
 S=read('scale.json');B=read('masks_bounds.json')
 assert set(S)=={k for k in m if k.startswith('ben_C_')}and len(S)==13
 for panel in ('ben_A','ben_B','ben_C'):
  group=[v for k,v in m.items()if k.startswith(panel+'_')and not k.endswith('_all')]
  assert len(group)==12
  union=sorted(set((x,y)for v in group for x,y in zip(v['x'],v['y'])))
  u=m[panel+'_all']
  assert list(zip(u['x'],u['y']))==union
 for k,r in S.items():
  q=Panel(dict(m[k],decade=Decimal('149.5')))
  row=q.verify('unit',r,F(1,1000))
  assert number(r['lo'])>F('2.49') and row['traces']==['LULU']
  assert number(r['proof']['cuts'][0]['h'])==1
  assert number(m[k]['decade'])==150
  assert number(B[k]['unit']['lo'])>2
 assert number(B['ben_C_all']['hill']['hi'])<F('2.062')
 return str(min(number(b['lo'])for b in S.values()))
def check_swaps(m):
 runs=read('swap.json');record={}
 for a,b in [('210','150'),('150','210')]:
  s=m[f'ben_C_{a}_8'];t=m[f'ben_C_{b}_8']
  assert s['x']==t['x'] and len(s['y'])==len(t['y'])==311
  z=runs[a];assert len(z['ids'])==311
  accepted=[];replaced=[]
  for j,w in enumerate(z['cases']):
   indices=[i for i,k in enumerate(z['ids'])if j==k]
   assert indices
   if 'yes'in w:
    # One witness on a union checks every assigned set with the same x normalization.
    u=s['x'].copy();v=s['y'].copy()
    if len(indices)==1:v[indices[0]]=t['y'][indices[0]]
    else:
     u.extend(s['x'][i]for i in indices)
     v.extend(t['y'][i]for i in indices)
    assert verdict(dict(s,x=u,y=v),w)
    accepted.extend(indices)
   else:
    for i in indices:assert not verdict(replace(s,i,t['y'][i]),w)
   replaced.extend(indices)
  assert sorted(replaced)==list(range(311))
  assert sorted(accepted)==(list(range(310))if a=='210'else [310])
  y=z['boundary'];L=number(y['lo']);H=number(y['hi'])
  assert F('324.25')<L<H<F('324.55057803')and H-L<F('.0003')
  assert not verdict(replace(s,-1,y['lo']),{'no':y['proof']})
  hits=[side for c in y['proof']['cuts']for i,side in c['endpoints']if i==310]
  assert hits and set(hits)=={'U'}
  for val in [y['hi'],Decimal('324.55057803')]:
   assert verdict(replace(s,-1,val),{'yes':y['witness']})
  record[a]=dict(positions=len(replaced),different=sum(x!=y for x,y in zip(s['y'],t['y'])),accepted=len(accepted),flip=[310],boundary=[str(y['lo']),str(y['hi'])])
 return record
def check_edges(m):
 src=read('source/edge.json');res=read('edge_bounds.json')
 assert set(src)==set(res)==set(map(str,range(150,236)))|{'151_pixel','152_pixel'}
 for k in (150,180,210,235):assert src[str(k)]==m[f'ben_C_{k}_8']
 assert all(v['x']==src['151']['x'] and len(v['x'])==311 and v['decade']==150 for v in src.values())
 for k,c in [('151_pixel','151'),('152_pixel','152')]:
  assert src[k]['y'][:-1]==src[c]['y'][:-1]
  assert src[k]['x'][-1]+Decimal('1523.75')==2025
 for k,w in [('151',0),('152',104),('151_pixel',105),('152_pixel',0)]:
  assert abs(number(src[k]['y'][-1])-F('324.25')-F(w,242+w))<F(1,10**8)
 changed=[str(x+Decimal('1523.75'))for x,y,z in zip(src['151']['x'],src['151']['y'],src['152']['y'])if y!=z]
 assert [F(q)for q in changed]==[1574,1579,2025]
 rejected=[k for k in src if not verdict(src[k],res[k])]
 assert rejected==['150','151','152_pixel']
 return dict(checked=len(src),rejected=rejected,changed=changed)
if __name__=='__main__':
 m=read('source/masks.json')
 r=dict(main_grid_fits=check_main(),scale_lower=check_scale(m),swaps=check_swaps(m),edge=check_edges(m))
 print(r)
 dump('secondary_audit.json',r)
