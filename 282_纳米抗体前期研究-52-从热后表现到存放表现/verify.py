"""Offline checks. Run after regenerating all tables. No optional libraries."""
from orders import *
from collections import Counter
def fits(b,o,r,e,time=False):
 # intervals for signal=-y relative to an arbitrary origin, with the widest common axis
 tail={}
 for u in reversed(b):
  z,t,l,h=axis(u[0]);q=Q(h-l)/(z-t+2*e);v=None
  for k in o:
   low=tail.get((u[0],k))if time else None
   if low is not None:v=low if v is None else max(v,low)
   if k in D[u]:
    a,d=D[u][k];lo=-(d+e)*q-r;hi=-(a-e)*q+r
    v=max(v,lo)if v is not None else lo
    if v>hi:return False
   if v is not None:tail[u[0],k]=v
 return True
def run():
 assert Counter(x['status']for x in inp('points.csv'))=={'used':137,'missing':1,'baseline':10}
 assert len(inp('differences.csv'))==138
 assert len(inp('ticks.csv'))==33
 scores=inp('orders.csv')
 for r in scores:
  b=cases[r['case']];o=seq(b)[int(r['order'][1:])-1];e=int(r['px']);v=Q(r['exact'])
  assert fits(b,o,v,e)
  if v:assert not fits(b,o,v-Q(1,10**9),e)
 for r in inp('summary.csv'):
  name=r['case'];b=cases[name];e=int(r['px'])
  if e!=2:continue
  p=Q(r['joint'])
  assert any(fits(b,o,p+Q(1,10**7),e,True)for o in seq(b))
  if p:assert not any(fits(b,o,p-Q(1,10**7),e,True)for o in seq(b))
  bins={tuple(fits((x,),o,Q(0),e)for x in b)for o in seq(b)}
  assert len(b)-max(map(sum,bins))==int(r['remove'])
  for k in range(1,len(b)+1):
   if any(all(map(any,zip(*s)))for s in itertools.combinations(bins,k)):break
  assert k==int(r['orders'])
  if name!='W':
   cuts=1;start=0
   for i in range(len(b)):
    if not any(all(w[start:i+1])for w in bins):cuts+=1;start=i
   assert cuts==int(r['segments'])
 out=inp('paired.csv');proofs=defaultdict(dict)
 for r in inp('witnesses.csv'):
  proofs[r['case'],r['model'],r['bound']][int(r['pos']),r['series']]=Q(r['y_exact'])
 for (name,ty,edge),vals in proofs.items():
  b=cases[name];p=b[0][0]
  assert len(vals)==sum(len(D[u])for u in b)
  for u in b:
   for k,(lo,hi)in D[u].items():assert lo-2<=vals[u[1],k]<=hi+2
  def loss(o):
   return max([Q(0)]+[vals[i,y]-vals[i,x]for (i,x)in vals for y in o if (i,y)in vals and o.index(x)<o.index(y)])
  s=dict(roles(p));v=loss(s[ty])-loss(s['Tm']);z,t,l,h=axis(p)
  val=v*(h-l)/2/(z-t+(-4 if (v>0)==(edge=='high')else 4))
  r=next(x for x in out if x['case']==name and x['model']==ty and x['px']=='2'and x['add_pp_nominal']=='0.0')
  assert Q(r[edge+'_exact'])==val
 assert len(proofs)==24
 for r in inp('optical_loss.csv'):assert r['loss_pp']==r['feasible_pp']
 assert all(sum(float(v[k])<float(v['Tm'])for v in inp('leave_one.csv')if v['case']=='F'and v['px']==e)==n for e in ('2','5')for k,n in [('frozen_1',14),('frozen_2',1)])
 for n in ('source/freeze.csv','source/history.csv'):
  assert hashlib.sha256(Path(n).read_bytes()).hexdigest() in ('f3fb94246adea8ac567d4ae141dfd63ecc76ba86429e30b97e036b8a25a765e7','12539f1b523cc9e5b5337294ecbce95504dc872eef57f6cd9a16a89cedbb46d4')
 if Path('SHA256SUMS.txt').is_file():
  for r in Path('SHA256SUMS.txt').read_text(encoding='utf-8-sig').splitlines():
   h,n=r.split('  ',1);assert hashlib.sha256(Path(n).read_bytes()).hexdigest()==h,n
 print(len(scores),'order checks;',len(proofs),'paired witnesses; offline verification OK')
if __name__=='__main__':run()
