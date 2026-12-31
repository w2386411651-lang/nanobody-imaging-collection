"""Exact derivative sign and root brackets for continuously varying K."""
from reader import *
from verify import mul,raw
from compact import poly,dot,build,query
from functools import reduce
from math import gcd,lcm
from itertools import chain
def plus(p,q):
 n=max(len(p),len(q))
 return [a+b for a,b in zip(p+[0]*(n-len(p)),q+[0]*(n-len(q)))]
def times(p,k):return [v*k for v in p]
def add_all(l):return reduce(plus,l)
def squares(l):return add_all([mul(p,p)for p in l])
def der(u):return [j*v for j,v in enumerate(u)if j]
def ints(u):
 d=lcm(*(v.denominator for v in u));V=[int(v*d)for v in u];q=gcd(*V)or 1
 return [v//q for v in V],F(d,q)
def derivative(R,h,common=False):
 n=len(R);m=len(R[0])-1
 x,L=ints([a[0]**h for a in R])
 flat,d=ints(list(chain.from_iterable(row[1:]for row in R)))
 y=[flat[m*i:m*i+m]for i in range(n)]
 P=[times(poly(x[:i]+x[i+1:]),v)for i,v in enumerate(x)]
 ps=add_all(P);H=[plus(times(v,n),times(ps,-1))[1:]for v in P]
 num=times(squares([add_all([times(v,sum(a))for v,a in zip(H,y)])]),m);den=squares(H)
 if not common:
  N=squares([add_all([times(v,m*a[k]-sum(a))for v,a in zip(P,y)])for k in range(m)])
  D=squares(P)
  num,den=plus(mul(num,D),mul(N,den)),mul(den,D)
 assert all(c>0 for c in den)
 A=plus(mul(der(num),den),times(mul(num,der(den)),-1))
 while A and not A[-1]:A.pop()
 assert A
 div=gcd(*A)
 A=[u//div for u in A]
 return A,L
def changes(A):
 s=[int(x>0)for x in A if x]
 return sum(a!=b for a,b in zip(s,s[1:]))
def value(P,x):
 a,b=x.numerator,x.denominator
 v=P[-1];w=1
 for c in P[-2::-1]:
  w*=b;v=v*a+c*w
 return v
def transposed(p,swap):
 R=raw(p)
 if swap:
  row,j,l=swap;ix=[j for x,j,y in p["rows"]if F(x)>0].index(row)
  R[ix][j],R[ix][l]=R[ix][l],R[ix][j]
 return R
def root(p,h,swap=None,common=False):
 R=transposed(p,swap);A,L=derivative(R,h,common)
 assert A[0]>0 and A[-1]<0 and changes(A)==1
 lo=R[0][0];hi=R[-1][0]
 def f(K):return value(A,L*K**h)
 assert f(lo)>0>f(hi)
 for j in range(51):
  mid=(lo+hi)/2
  if f(mid)>0:lo=mid
  else:hi=mid
 assert f(lo)>0>=f(hi)
 # Positive amplitude checks using a small interval around the root.
 m=len(R[0])-1;mu=[mean(row[1:])for row in R]
 G=[(1/(1+(hi/r[0])**h),1/(1+(lo/r[0])**h))for r in R]
 low=ss=0
 for i,j in combinations(range(len(R)),2):
  a=max(F(0),G[j][0]-G[i][1]);b=G[j][1]-G[i][0]
  low+=min((mu[j]-mu[i])*a,(mu[j]-mu[i])*b);ss+=b*b
 amin=low/ss
 if not common:
  qs=[]
  for k in range(1,m+1):
   mn=sum(min((row[k]-v)*l,(row[k]-v)*r)for (l,r),row,v in zip(G,R,mu))
   qs.append(mn/sum(u*u for u,_ in G) if mn<0 else 0)
  amin+=min(qs)
 assert amin>0
 S=build(R,h);s=query(S,(lo+hi)/2)
 return dict(lo=lo,hi=hi,K=float((lo+hi)/2),amplitude_lower=float(amin),rss_at_mid=float(s['common_rss'if common else'individual_rss']),changes=1)
def examples():
 P={**get('panels'),**get('external')}
 result=[];rows=[]
 for k,row,col1,col2 in [('R4D1',12,2,3),('U2',9,1,3),('T32',33,1,2),('X8',25,1,2),('X7',11,1,3),('X9',8,1,2)]:
  for h in ([1,2]if k in ('X8','X7','X9','T32')else[1]):
   swap=(row,col1,col2);p=P[k]
   a=root(p,h);b=root(p,h,swap);c=root(p,h,None,True)
   assert a['hi']<b['lo']or b['hi']<a['lo']
   result.append(dict(group=k,h=h,swap=swap,file=a,moved=b,common=c))
   rows.append([k,h,*swap,a['K'],b['K'],c['K'],b['K']/a['K']])
   print(k,h,'file, moved, one',[round(z['K'],7)for z in [a,b,c]],flush=True)
 dump('examples',result)
 write('examples','group h row first second file_K moved_K common_K moved_over_file',rows)
if __name__=='__main__':examples()
