"""Cross-check interior points and both sides of finite log boundaries.
This implementation has two free scale factors and all fitted node heights.
"""
from read_cftr import *
import sys
sys.path.insert(0,'../../.research-deps')
from scipy.optimize import linprog
from math import log2,isfinite
def solve(rows,K,t,limit):
 # Heights 0..N-1, two multipliers, one offset.
 n=sum(map(len,rows));A=[];B=[];p=[];ds=[]
 def add(b,*items):
  z=[0.]*(n+3)
  for i,v in items:z[i]+=v
  A.append(z);B.append(b)
 for j,line in enumerate(rows):
  vals=[float(F(v))for x,i,y in line for v in y];D=max(vals)-min(vals);ds.append(D)
  for x,i,y in line:
   l,u=sorted(float(F(v))/D for v in y);k=len(p)
   p.append(log2(float(F(x)))-j*t if F(x)else -float('inf'))
   add(0,(k,1),(n+j,-u-.05),(-1,-j));add(0,(k,-1),(n+j,l-.05),(-1,j))
 for i,x in enumerate(p):
  for j,y in enumerate(p):
   if x<=y:
    add(0,(i,1),(j,-1))
    if isfinite(x):add(K*(y-x),(j,1),(i,-1))
 if limit:
  add(0,(n+1,ds[0]),(n,-2*ds[1]));add(0,(n+1,-ds[0]),(n,.5*ds[1]))
 res=linprog([0.]*(n+3),A,b_ub=B,bounds=[(None,None)]*n+[(1,None),(1,None),(None,None)],method='highs',options={'primal_feasibility_tolerance':1e-9})
 assert res.status in (0,2),res.message
 return res.success
if __name__=='__main__':
 assert __debug__
 data,_=load();count=0
 samples=[[data['A_G3a_%d_%s'%(j,s)]for s in 'BC']for j in (1,2,3)]
 def num(x):return float(x)if 'inf'in x else float(F(x))
 for obj in json.loads(Path('steepness.json').read_bytes()):
  segs=[(num(l),num(u))for l,u in obj['inner']];pts={-14.,-4.,-1.,0.,1.,2.,3.,5.,14.}
  for l,u in segs:
   for x in (l,u):
    if isfinite(x):pts.update([x-.0001,x+.0001])
  for t in pts:
   expect=any(l<=t<=u for l,u in segs)
   if any(abs(t-z)<1e-8 for pair in segs for z in pair):continue
   obs=all(solve(b,float(F(obj['K'])),t,obj['bounded'])for b in samples)
   assert obs==expect,(t,obj['K'],obj['bounded'],obs)
   count+=1
 print(count);dump('log_check.json',{'matches':count})
