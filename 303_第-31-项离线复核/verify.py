"""Independent algebra checks. Work entirely in the original vertical units."""
from count import *
import csv
from itertools import product
def labelled():
 data=get('labelled');q=get('alt_tnf')
 for v in q['tests']:
  r,=[t for t in data if t['mode']=='base'and v['name']==t['name'] and F(t['H'])==v['H']and v['h']==t['h']]
  assert r['codes']==''.join(str(int(t['feasible']))for t in v['solutions'].values())
  for a,b in zip(r['checks'],v['solutions'].values()):
   if b['feasible']:
    l,rgt=a['interval'];s=1/b['K_nM']**v['h']
    assert s>=float(F(l))*(1-1e-8)and(rgt is None or s<=float(F(rgt))*(1+1e-8))
 for r in data:
  if r['mode']=='base' and r['name']!='T27':assert r['codes']!='1110'
 return len(q['tests'])*4
def allcheck(Q,h,d,H):
 # fixed H cases may have a negative individual upper before d is large enough
 D,b=expand(Q)
 if H is not None and b>=min(min(y)for x,j,y in Q if x)+D*d:return '000'
 X,B,U,pair,edge,R=instance(Q,h,d,H)
 n=len(X);k=len(R[0]);base=B[:-n*(n-1)*k]
 I=range(k);M=base+[z for i,j in combinations(range(n),2)for z in pair(i,j,I,I)]
 vals=[feasible(q)for q in (B,M,base+U)]
 return ''.join(str(int(bool(v)))for v in vals)
def validate():
 P=get('panels');ordr=get('ordering');count=0
 for z in ordr.values():
  k=z['key'];H=F(z['H'])if z['H']else None;h=z['h'];d=F(z['d'])
  Q=rows(P[k])
  assert allcheck(Q,h,d,H)==z['codes']
  for i,(l,u) in enumerate(z['bounds']):
   assert F(u)-F(l)<=F(1,2**38)
   if l!=u:
    assert allcheck(Q,h,F(l),H)[i]=='0'
   assert allcheck(Q,h,F(u),H)[i]=='1'
   count+=1
 print('checked caps',count)
 return count
def brute():
 # Complete enumeration of tiny grids even with equal readings and ambiguous order.
 from solve import pin,movable
 import random
 rng=random.Random(260012)
 check=0
 for k,n in [(2,4),(3,3)]:
  for trial in range(6):
   Q=[(F(0),0,[F(1)]*k)]+[(F(x),j+1,[F(rng.randrange(0,5)+2*j)for _ in range(k)])for j,x in enumerate([1,3,7,20][:n])]
   for h,d in [(1,F('0.18')),(2,F('0.3'))]:
    for H in [None,F(2)]:
     D,b=expand(Q)
     if H and b>=min(min(y)for x,j,y in Q if x)+d*D:continue
     X,B,U,pair,edge,R=instance(Q,h,d,H);base=B[:-n*(n-1)*k]
     vals=[]
     for z in product(permutations(range(k)),repeat=n-1):
      w=[range(k),*z]
      vals.append(bool(feasible(base+[p for i,j in combinations(range(n),2)for p in pair(i,j,w[i],w[j])])))
     assert any(vals)==bool(feasible(B)) and all(vals)==bool(feasible(base+U))
     assert all(vals)==bool(movable(Q,h,'all')(d)if not H else pin(Q,h,'all',H)(d))
     if H:
      # shared free background with finite H, test all via the analytic theorem
      a=movable(Q,h,'all',H)(d)
      x,y,u,pa,ed,rank=instance(Q,h,d,None)
      caps=[line(0,H-1,max(q)-d*D-H*(min(q)+d*D))for s,j,q in x]
      assert bool(a)==bool(feasible(y[:1]+u+caps))
     check+=len(vals)
 print('brute',check);return check
if __name__=='__main__':dump('verify',dict(paired=labelled(),exhaustive=brute(),thresholds=validate()))
