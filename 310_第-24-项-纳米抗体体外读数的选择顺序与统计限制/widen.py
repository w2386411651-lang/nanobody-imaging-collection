"""Exact lower bounds by subsets. A single rational saturating curve for each upper bound."""
from drop import *
from decimal import Decimal,localcontext
from math import prod
def margin(x,l,u,ix):
 scan=Scan([x[i]for i in ix])
 a=[l[i]*10**6 for i in ix];b=[u[i]*10**6 for i in ix]
 q,_,ids=interval(scan,a,b)
 return F(q,10**9),[ix[i]for i in ids]

def roots(x,l,u,ids):
 p=[1/prod(x[i]-x[j]for j in ids if i!=j) for i in ids]
 y=[l[i]if a<0 else u[i]for i,a in zip(ids,p)]
 def coef(w):
  return [sum(t*f(x[i]) for t,i in zip(w,ids)) for f in (lambda z:1,lambda z:2*z,lambda z:z*z)]
 a,b,c=coef([-q*r for q,r in zip(p,y)]);d,e,f=coef(list(map(abs,p)))
 A=a*e-b*d;B=2*(a*f-c*d);C=b*f-c*e
 assert A and B*B>4*A*C
 with localcontext()as ctx:
  ctx.prec=55
  dec=lambda v:Decimal(v.numerator)/Decimal(v.denominator)
  for s in (-1,1):
   t=(-dec(B)+s*dec(B*B-4*A*C).sqrt())/dec(2*A)
   if t<=0:continue
   k=F(round(t,20))
   delta=(a*k*k+b*k+c)/(d*k*k+e*k+f)
   if delta>0:yield k,delta

def check(key,r,depth,lock=()):
 x=[F(v)for v,_,s in r];l=[min(map(F,s))for _,_,s in r];u=[max(map(F,s))for _,_,s in r]
 scores=sorted((margin(x,l,u,ix),ix)for ix in combinations(range(8),8-depth)if set(ix).isdisjoint(lock))
 (lo,ids),ix=scores[0]
 assert lo>0
 options=[]
 for k,delta in roots(x,l,u,ids):
  i,j=ids[:2]
  t=[z/(z+k)for z in x]
  amp=(u[j]-l[i]+2*delta)/(t[j]-t[i])
  base=l[i]-delta-amp*t[i]
  if amp<=0:continue
  hi=max(max(l[h]-base-amp*t[h],base+amp*t[h]-u[h])for h in ix)
  options.append((hi,base,amp,k))
 hi,a,b,k=min(options)
 print(key,depth,float(lo),float(hi),ix,flush=True)
 assert lo<=hi<lo+F(11,10**10)
 return dict(omit=depth,lo=str(lo),hi=str(hi),keep=ix,active=ids,curve=list(map(str,[a,b,k])),subsets=len(scores))
if __name__=='__main__':
 a=json.loads(Path('drop.json').read_bytes())
 data={**source(),**json.loads(Path('source/extra.json').read_bytes())}
 out={k:[check(k,r,d)for d in range(a[k]['minimal'])]for k,r in data.items()if a[k]['minimal']}
 dump('widen.json',out)
 locked=[check('E2',data['E2'],d,[3])for d in (2,3)]
 dump('locked.json',locked)
