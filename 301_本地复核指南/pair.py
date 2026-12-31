"""Certified pairwise RSS decisions for fixed-exponent candidates.
Sign convention D = RSS(right) - RSS(left), so D>0 prefers the smaller K.
All decision inequalities below use rational or integer arithmetic.
"""
from reader import *
from verify import raw
from compact import dot
from math import isqrt
from itertools import product
from functools import cache
BIG=10**40
UNIT=10**14
def roots(v):
 x=isqrt(v.numerator*BIG**2//v.denominator)
 return F(x,BIG),F(x+1,BIG)
def projection(R,h,K2):
 # K specified through its square. Bracket all shape coefficients at scale BIG.
 z=[u[0]**h for u in R]
 n=len(z);m=len(R[0])-1
 u=[mean(v[1:])for v in R]
 C=[[v-a for v in row[1:]]for row,a in zip(R,u)]
 rad=[dot(w,w)for w in C]
 lo,hi=roots(K2**h)
 g=[(a/(a+hi),a/(a+lo))for a in z]
 W=[(sum(v[0]for v in g)/n,sum(v[1]for v in g)/n)]*n
 r=[(v[0]-w[1],v[1]-w[0])for v,w in zip(g,W)]
 def sq(v):
  a,b=v;return (min(a*a,b*b)if a*b>0 else F(0),max(a*a,b*b))
 def sm(A):return sum(y[0]for y in A),sum(y[1]for y in A)
 def prod(v,w):
  q=[a*b for a in v for b in w];return min(q),max(q)
 def dv(v,w):
  a,b=w;assert a>0
  return prod(v,(1/b,1/a))
 def scalar(v):return (v,v)
 gg=sm(list(map(sq,g)));rr=sm(list(map(sq,r)))
 zmu=sm([prod(v,scalar(y))for v,y in zip(r,u)])
 M=dv(prod(sq(zmu),scalar(m)),rr)
 nominal=dv(zmu,rr)
 smallest=nominal[0]-sum(g[i][1]*roots(rad[i]*F(m-1,m))[1]for i in range(n))/gg[0]
 V=[[dv(prod(prod(g[i],g[j]),roots(rad[i]*rad[j])),gg) for j in range(n)]for i in range(n)]
 rawpart=sm([dv(sq(sm([prod(g[i],scalar(C[i][j]))for i in range(n)])),gg)for j in range(m)])
 return M,V,sm([M,rawpart]),smallest
def form(R,h,x2):
 m=len(R[0])-1;n=len(R)
 Y=[v for row in R for v in row[1:]]
 scale=F(UNIT)/(max(Y)-min(Y))**2
 L,A,a,u=projection(R,h,x2/2)
 H,B,b,v=projection(R,h,2*x2)
 def delta(l,r):
  lo=(l[0]-r[1])*scale;hi=(l[1]-r[0])*scale
  value=round((lo+hi)/2)
  assert value-1<=lo<=hi<=value+1
  return value
 M=delta(L,H);rawgain=delta(a,b)
 G=[[delta(p,q)for p,q in zip(row,col)]for row,col in zip(A,B)]
 return M,G,rawgain,min(u,v)>0
@cache
def signs(n):
 return [(1,*q)for q in product([1,-1],repeat=n-1)]
def score(A,v):return sum(x*dot(w,v)for x,w in zip(v,A))
def basic(M,A):
 n=len(A);err=n*n+1
 core=M+sum(A[i][i]for i in range(n))
 rad=sum(abs(A[i][j])for i in range(n)for j in range(n)if i!=j)
 if core>rad+err:return 'left',None
 if core<-rad-err:return 'right',None
 if n>14:return 'pending',None
 pts=[(M+score(A,v),v)for v in signs(n)]
 l,r=min(pts),max(pts)
 if l[0]<-err and r[0]>err:return 'both',[l,r]
 return 'pending',[l,r]
def sgn(z):return 'left'if z>1 else 'right'if z< -1 else 'tie?'
def run(P):
 out=[];cc=Counter()
 for k,p in P.items():
  if k.startswith('C'):continue
  R=raw(p)
  for h in [1,2]:
   for i in range(len(R)-1):
    M,A,t,positive=form(R,h,R[i][0]*R[i+1][0])
    choice,w=basic(M,A)
    key=k+' '+str(h)+' '+str(i)
    out.append(dict(key=key,h=h,group=k,index=i,M=M,A=A,file=t,positive=positive,code=choice,witness=w))
    cc[h,choice]+=1
 print(cc,[(d['key'],d['M'],d['file'])for d in out if d['code']=='pending'][:16])
 dump('matrices',out)
if __name__=='__main__':run(get('panels'))
