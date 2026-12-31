"""Exact rational examples. All data here are synthetic."""
from reader import *
def sharp(fixed):
 pts=[(0,10018,9997,77838),(0,10015,10175,79539),(0,10006,9971,81091),(0,9954,9868,81453)]if fixed else [(-66,10085,9868,77322),(2,10017,10000,77851),(14,10000,10239,80000),(18,9983,10000,82149),(19,9915,9868,82678)]
 ix=list(range(-1 if fixed else -2,3))
 ans=[]
 for missing,witness in zip(ix,pts,strict=True):
  b,a,t,w=[F(i,10000)for i in witness];assert 4<=w<=16 and min(t,a)>0
  if fixed:assert b==0
  err=[]
  for k in ix:
   if k==missing:continue
   z=F(8)**k;y=z/(1+z)+F((-1)**abs(k),1000)
   pred=b+a*w**k/(t+w**k)
   for delta in [F(-1,10000),F(1,10000)]:
    err.append(abs(pred-y-delta))
  assert max(err)<F(1,2000)
  ans.append(dict(omitted_k=missing,b_a_t_w=[b,a,t,w],worst_error=max(err)))
 return ans
def gap():
 x=[F(1,4),F(1),F(36,25),F(9,4)]
 y=[F('2.8'),None,F('4.3'),F('3.9')]
 rec=[]
 for h,u,v in [(1,F('.39'),F('.867')),(2,F('.335'),F('.48'))]:
  b=3-v/u;t=u/(1-u);A=[(3+j-b)*(1+t)for j in [0,1]]
  assert b>0 and A[1]<=2*A[0]and A[0]>0
  for j,a in enumerate(A):
   for X,Y in zip(x,y):
    pred=b+a/(1+t/X**h)
    assert abs(pred-(Y if Y is not None else 2+3*j))<=1
  rec.append(dict(h=h,b=b,t=t,amps=A))
 c=F(3,10)*F(216,91);lo=(c-F(6,35))/F(15,10);hi=(F(9,10)*F(27,19)-c)/F(16,10)
 assert lo==F(164,455)>hi==F(9801,27664)
 return dict(witnesses=rec,u_lower=lo,u_upper=hi)
def one_col():
 for h,t,a,y in [(1,F(2),F(3),F(3,2)),(2,F(8,7),F(15,7),F(5,3))]:
  assert [a/(1+t/F(x)**h)for x in [1,2,4]]==[1,y,2]
 e=F(1,100)
 assert (1+e)/(1-e)<(F(5,3)-e)/(F(3,2)+e)
 return True
if __name__=='__main__':
 out=dict(fixed=sharp(True),free=sharp(False),gap=gap(),one_column=one_col())
 print(out['gap'])
 dump('examples',out)
