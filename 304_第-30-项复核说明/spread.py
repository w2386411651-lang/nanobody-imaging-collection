"""Tight lower bound on the smallest allowable spread of three K values, including existence."""
from math import sqrt
from fractions import Fraction as F
import triples
from exponent import T,N,key1,key2,ends,split,rates
from cohort import get,dump
def enclose(W):
 p={k:tuple(F(q,N)for q in v)for k,v in W.items()}
 i,j=key1;m,n=key2
 def inc(x,y):return x[0]+y[0],x[1]+y[1]
 def scale(c,x):return c*x[0],c*x[1]
 def mul(x,y):return x[0]*y[0],x[1]*y[1]
 def inv(x):
  assert x[0]>0
  return 1/x[1],1/x[0]
 def shift(x,y):return inc((x,x),y)
 gap=inc(scale(c,p[m]),scale(-d,p[n][::-1]))
 if gap[0]<=0:return
 t=scale(d-c,inv(gap))
 t1=mul(shift(a-b,scale(a,mul(p[i],t))),inv(scale(b,p[j])))
 amp2=scale(a,shift(1,mul(p[i],t)))
 amp3=scale(d,shift(1,mul(p[n],t)))
 if amp3[0]<amp2[1]/2 or amp3[1]>amp2[0]:return
 if max(t1[1],t[1])>4*min(t[0],t1[0]):return
 for r,v,w in zip(rows,[t1,t,t],[scale(F(1,2),amp2),amp2,amp3]):
  for x,l,u,k in r:
   M=shift(1,mul(p[k],v))
   if k not in (i,m) and l*M[1]>w[0]:return
   if k not in (j,n) and u*M[0]<w[1]:return
 return t1,t
def test(l,r,P,Q,depth=0):
 assert depth<22
 v=enclose(rates(P,Q))
 if v:return [[str(l),str(r)]]
 mid=(l+r)/2;M=split(P,Q)
 return test(l,mid,P,M,depth+1)+test(mid,r,M,Q,depth+1)
def main():
 global a,b,c,d,rows
 triples.src=get('cohort')['series']
 rows=[triples.points(i,F('.21'),1)for i in T]
 assert 8*max(t[0][0]for t in rows)<=min(t[-1][0]for t in rows)
 i,j=key1;m,n=key2
 base={k:1/(10**9*x)for r in rows for x,l,u,k in r}
 lo={k:l for r in rows for x,l,u,k in r};hi={k:u for r in rows for x,l,u,k in r}
 a,b,c,d=lo[i],2*hi[j],lo[m],hi[n]
 P={k:ends(x)for k,x in base.items()};Q={k:ends(x*x)for k,x in base.items()}
 assert F(3,2)<F(get('exponent')['threshold'][0])
 blocks=test(F(3,2),F(2),split(P,Q),Q)
 p={k:x*x for k,x in base.items()}
 t=(d-c)/(c*p[m]-d*p[n])
 t1=(a-b+a*p[i]*t)/(b*p[j])
 A=a*(1+p[i]*t)
 amp=[A/2,A,d*(1+p[n]*t)]
 assert min(amp)*2==max(amp)and t1>t
 for r,v,w in zip(rows,[t1,t,t],amp):
  for x,l,u,k in r:assert l<=w/(1+p[k]*v)<=u
 print('spread blocks',len(blocks),sqrt(float(t1/t)))
 dump('spread.json',dict(blocks=blocks,squared_ratio=str(t1/t),K_nm=[sqrt(float(q))for q in [t1,t,t]],amp=list(map(str,amp)),T=list(map(str,[t1,t,t]))))
if __name__=='__main__':main()
