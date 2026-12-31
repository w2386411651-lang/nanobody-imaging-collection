"""Standalone check of published numeric inputs and regenerated results."""
import sys,json,hashlib,subprocess
from common import *
from fractions import Fraction as F
from orders import names
if not __debug__:raise RuntimeError('Run with assertions enabled.')
def eq(x,y):assert abs(float(x)-float(y))<1e-8,(x,y)
def grab(filename,**kw):
 v,=[r for r in read(filename)if all(r[k]==str(t)for k,t in kw.items())]
 return v
def check():
 raw=read('source/independent')
 assert len(raw)==len(set((x['panel'],x['pos'],x['series'])for x in raw))==140
 assert len(double)==97 and sum(s in blue for p,j,s in double)==72
 assert max(abs(a-b)for (p,j,s),(a,b)in double.items()if s in blue)==2
 for u in raw:
  k=(u['panel'],int(u['pos']),u['series'])
  if u['y']:
   assert double[k][1]==float(u['y'])
   assert abs(convert(u['panel'],float(u['y']))-float(u['value']))<.12
  else:assert k not in double
 for p in panel:
  for u in read('source/axes'):
   if u['panel']==p:
    v=grab('source/independent_axes',panel=p,value=u['level'])
    assert int(u['left'])<=float(v['y'])<=int(u['right'])
    assert abs(convert(p,float(v['y']))-float(v['value']))<.19
 assert len(read('readings'))==140
 z=json.loads(subprocess.check_output([sys.executable,'-B','check_orders.py'],text=True))
 for a,b in [('all','all'),('G_only','G'),('without_shared','no_cross'),('four_readable','clear')]:
  r=grab('orders_all',selection=b,px=2,scope='all')
  for x,y in [('n','n'),('minimax_pp','free_lower'),('min_positions_to_drop','omit'),('min_orders_to_cover','cover')]:eq(z[a][x],r[y])
  assert F(z[a]['exact_pp'])==F(r['free_fraction'])
 assert len(read('clique'))==15 and all(float(t['X_minus_Y_first'])>0 and float(t['Y_minus_X_second'])>0 for t in read('clique'))
 assert all(float(t['pair_lower'])<=float(t['free_lower'])<=float(t['fixed_lower'])for t in read('orders_all'))
 for n in ('all','strict','clear','no_cross'):
  assert grab('orders_all',selection=n,scope='all',px=2)['cover']=='6'
 eq(grab('orders_all',selection='strict',scope='all',px=2)['free_lower'],F(1925,232))
 # Independently bound arbitrary positive series rescaling by all directed paths.
 for sel in ['all','no_cross','strict','clear','G']:
  A=names[sel]
  for e in [2,5,10,20]:
   def ratios(a,b):
    vals=[]
    for p,j in A:
     u=obtain(p,j,a,e)[5]+e
     v=obtain(p,j,b,e)[4]-e
     vals.append(max(0.,(Y[p]+e-u)/(Y[p]+e-v)))
    return max(vals)
   mat={(a,b):ratios(a,b)for a,b in itertools.permutations(blue,2)}
   def product_max(perm):
    return max(math.prod(mat[a,b]for a,b in zip(seq,seq[1:]))for n in range(1,5)for seq in combinations(perm,n))
   t=min(product_max(perm)for perm in itertools.permutations(blue))
   r=grab('rescaling',selection=sel,px=e,criterion='free')
   eq(r['feasible'],t);assert r['equal']=='1'
 r=grab('band_pair',panel='G',pos=6,divisor=2,px=2)
 eq(r['gap'],150*496/1043.5)
 eq(r['replicate_gap'],150*(530.5-34.5*2/math.sqrt(3))/1043.5)
 eq(r['weaker_gap'],150*(411-16*2/math.sqrt(3))/1043.5)
 assert len(read('sensitivity'))==600 and min(float(x['gap'])for x in read('sensitivity'))>65.8
 assert all(int(grab('panels',panel=p,left=a,right=b,omitted=0)[k])==6 for p,k in [('H','pos'),('I','neg')]for a,b in pairs[2:4])
 for p in ('G','H','I'):
  for a,b in pairs[2:4]:
   for u in read('deletions'):
    if (u['panel'],u['left'],u['right'])==(p,a,b):
     assert float(u['area_min'])>0 if p=='H'else float(u['area_max'])<0
 assert len(read('reporter_pairs'))==15 and len(read('prior'))==10
 assert grab('intersection',G_pos=2,panel='H',px=2,series='both')['overlap']=='0'
 assert all(int(grab('paired_signals',panel='G',pos=5,px=e)['opposite'])for e in (2,5,10))
 assert len(read('source/earlier'))==27
 for v in read('prior'):
  k=int(v['complete']);assert sum(int(v[j])for j in ('agree','reverse','unclear_tied'))==k*(k-1)//2
 print('Verified independently: 97 double reads, 72 binding marks, 24 orders, covers, bounds and calibrations.')
 if Path('SHA256SUMS.txt').is_file():
  for line in Path('SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
   h,name=line.split('  ',1);assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==h,name
  print('Verified hashes.')
if __name__=='__main__':check()
