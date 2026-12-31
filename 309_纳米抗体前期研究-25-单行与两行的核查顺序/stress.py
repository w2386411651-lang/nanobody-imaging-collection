"""Verify rational examples, tampering rejections and cross-candidate conclusions."""
from fractions import Fraction as F
from itertools import combinations
from copy import deepcopy
from math import prod
from read_cftr import dump
from paths import read,unpack
from audit import data,checksub,verify_paths
def gap(t,y,i,j,k):return (y[j]-((t[k]-t[j])*y[i]+(t[j]-t[i])*y[k])/(t[k]-t[i]))/2
def inc(x,y):
 s=[(b-a)/(v-u)for a,b,u,v in zip(y,y[1:],x,x[1:])]
 assert all(a>b for a,b in zip(s,s[1:]))and s[-1]>0
def five(h):
 t=list(map(F,[0,4,5,6,7]));y=[10,30,35-h,39-2*h,F('42.9')-3*h]
 inc([1/(8-v)for v in t],y)
 def e(omit):
  i,*js,k=[a for a in range(5)if a not in omit]
  return max(gap(t,y,i,j,k)for j in js)
 p=sorted((e([i]),i)for i in range(5))
 q=sorted((e(s),s)for s in combinations(range(5),2))
 assert p[0]==(F('0.35'),0)and p[1][0]>p[0][0]
 assert q[0]==(2*h/5,(3,4))and q[1][0]>q[0][0]
 assert min(v for v,s in q if 0 in s)==F(1,40)
 return str(1/(16*h))
def six(h,n):
 t=sorted(list(map(F,[0,4,4.5,5,6,7]))+[4+F(j,2*(n+1))for j in range(1,n-5)])
 X=[1/(8-z)for z in t]
 k=F(1,500);d=F('4.3')/F('2531.05')
 f=[F('2555.24')*x/(x+k)for x in X];y=f[:];y[0]+=h;y[-2:]=[F(2544),F('2547.9')]
 inc(X,y);assert max(y)<2600
 assert max(abs(Y-F('2548.25')*(1+d)*x/(x+d))for Y,x in zip(y[1:],X[1:]))<=F('.39')
 core=[t.index(v)for v in [0,4,5,6,7]]
 def lower(omit):
  return max(gap(t,y,*s)for s in combinations(core,3)if not set(s)&set(omit))
 assert min(lower((i,))for i in range(1,n))>F('.39')
 assert min(lower(s)for s in combinations(range(n),2)if s!=(n-2,n-1))>=F(1,40)
 ids=[t.index(v)for v in [0,4,F(9,2),5]]
 w=[(X[i]+k)**2/prod(X[i]-X[j]for j in ids if j!=i)for i in ids]
 assert sum(w)==0 and sum(X[i]*v for i,v in zip(ids,w))==1
 assert sum(y[i]*v for i,v in zip(ids,w))==w[0]*h<0
 assert -w[0]/sum(map(abs,w))==F(32258,5134761)
 return str(1/(40*h))
def controls():
 K='A_T27_1_B';D=data('main_raw');rows,span=D[K]
 tag=read('proof/main_raw')[K];v=read('estimates')['main_raw'][K]['mix']
 p={unpack(k):checksub(rows,unpack(k),q,span,'raw')[0]for k,q in tag.items()}
 verify_paths(p,'mix',v,span)
 count=0
 for field,val in [('H',['0','0']),('status','nested'),('penalty',['0','0']),('first',[[5]]),('pair',[[2,7]])]:
  b=deepcopy(v);b[field]=val
  try:verify_paths(p,'mix',b,span)
  except ValueError:count+=1
  else:raise ValueError('report corruption accepted')
 for field,val in [('weights',[]),('terms',[]),('base','100'),('lo','-1'),('hi','0')]:
  b=deepcopy(tag['7']);b['mix'][field]=val
  try:checksub(rows,(7,),b,span,'raw')
  except ValueError:count+=1
  else:raise ValueError('witness corruption accepted')
 return count
if __name__=='__main__':
 assert __debug__
 q=dict(five_exact=[five(F(1,h))for h in [17,1000,10**6,10**11]],six_lower={str(n):[six(F(1,h),n)for h in (10**6,10**11)]for n in [6,11,21]},rejected_corruptions=controls())
 print(q);dump('stress.json',q)
