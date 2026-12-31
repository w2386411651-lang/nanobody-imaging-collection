from fractions import Fraction as F
from math import sqrt
def param(data):
 n=len(data)
 ys=[F(t['actual'])for t in data]
 z=[F(t['NanoMelt'] or t['actual'])for t in data]
 b=[F(t['NBsTem'])for t in data]
 def center(v):return [u-sum(v)/len(v)for u in v]
 def dot(x,y):return sum(a*b for a,b in zip(x,y))
 Y=center(ys); Z=center(z); B=center(b)
 T=dot(Y,B)**2/dot(B,B)
 A=dot(Y,Z);c=dot(Z,Z)-A*A/T
 u=[y for y,t in zip(Y,data)if not t['NanoMelt']]
 m=len(u);s=sum(u); v=dot(u,u)
 g,h=(sum(ys)-sum(z))/n,1-A/T
 return tuple(map(F,(n,T,c,m,s,v,g,h,A)))
def evaluate(params,l):
 n,T,c,m,s,v,g,h,A=params
 a,b,d,e=l-1+m/n,s/n,s/T,l-1+v/T
 det=a*e-b*d
 x,y=(g*e-h*b)/det,(h*a-g*d)/det
 L=m*x*x+2*s*x*y+v*y*y
 H=c+(g*x*m+h*y*v+(g*y+h*x)*s)+l*L
 return H,L,det,A+x*s+y*v
def curve(data):
 p=param(data)
 n,T,c,m,s,v,g,h,A=p
 assert n==131 and m==13 and c<0 and A>0 and v*m>s*s
 assert (m/n+v/T)<F(3,5)
 # Positive definiteness on [0, 0.4] follows from the trace bound.
 for name,l,u,sg in [('near',F(2),F(4),-1),('far',F(3,10),F(4,10),1)]:
  assert sg*evaluate(p,l)[0]<0 and sg*evaluate(p,u)[0]>0
  for _ in range(95):
   t=(l+u)/2
   if sg*evaluate(p,t)[0]<0:l=t
   else:u=t
  H1,L1,det1,num1=evaluate(p,l)
  H2,L2,det2,num2=evaluate(p,u)
  assert num1>0 and num2>0 and det1>0 and det2>0
  # L increases on the far interval, decreases on the near interval.
  lo,hi=sorted((L1/m,L2/m))
  assert A*A>v*m*hi and hi-lo<F(1,10**21)
  yield name,l,u,lo,hi,sqrt(float(lo))

def run():
 import csv
 with open('source/combined.csv',encoding='utf8')as q:data=list(csv.DictReader(q))
 with open('certificate.csv','w',newline='',encoding='utf8')as q:
  z=csv.writer(q,lineterminator='\n')
  z.writerow('endpoint lambda_low lambda_high mse_low mse_high rmse'.split())
  for name,l,u,lo,hi,r in curve(data):
   z.writerow([name,l,u,lo,hi,r])
 print('Two endpoints bracketed by exact rational intervals.')
if __name__=='__main__':run()
