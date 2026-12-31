"""Standalone exact arithmetic certificate for five independent closed rectangles.
Standard Python only. Run without -O. Decimal is used for proposing bounds only.
"""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from functools import lru_cache
if not __debug__:raise RuntimeError('Assertions must be enabled')
X=list(map(F,'38.25 183.25 327.25 459.25 501.25'.split()))
Y=list(map(F,'6.26366120 51.70185185 215.42810761 320.72745358 324.55057803'.split()))
HEIGHT=F('318.52911955')
E=F('1.85');S=150
# Each row omits its own point. The normalized coordinate uses the last remaining x.
PAR=[
 '1.2 0.0012265401610025424 1.0240118602204862 0.9771955797691446',
 '1.2 0.00023555028939502748 1.025112214252326 0.9779009004731876',
 '1.1 0.0000814229840262784 1.0252687482746534 0.9752571836762148',
 '1.1 0.00016622254114194123 1.012228142809337 0.9733587056176871',
 '1.1 0.0004776972806865028 0.9990819468063445 0.9448380159763496']
@lru_cache(None)
def power(r):
 n,m=r.numerator,r.denominator
 q=10**12
 with localcontext()as ctx:
  ctx.prec=35
  a=int(D(q)*D(10)**(D(n)/D(m)))
 # Raise positive endpoints to m and clear all denominators. Only integer comparisons decide.
 target=10**(12*m+n)
 assert 0<a and a**m<=target<=(a+1)**m
 return F(a,q),F(a+1,q)
def ratio(v):
 a,b,c,d=v
 assert a<b<c<d
 return ((b-a)*(d-c))/((c-a)*(d-b))
def prove():
 # 1..4 impose ULUL, 2..5 impose LULU. X positions are in pixels on a log axis.
 h=F(9,8)
 assert all(b-a>2*E for axis in [X,Y]for a,b in zip(axis,axis[1:]))
 z=[power((x+((-1)**(i+1))*E-X[-1])*h/S)for i,x in enumerate(X)]
 v=[y+(-1)**i*E for i,y in enumerate(Y)]
 assert all(b[0]>a[1]for a,b in zip(z,z[1:]))
 # R decreases in slots 1,3 and increases in slots 2,4.
 largest=ratio([z[i][i%2]for i in range(4)])
 smallest=ratio([z[i][i%2]for i in range(1,5)])
 assert largest<ratio(v[:4]) and smallest>ratio(v[1:])
 print('first four require h < 9/8',float(largest),'<',float(ratio(v[:4])))
 print('last four require h > 9/8',float(smallest),'>',float(ratio(v[1:])))
 margins=[]
 for omit,s in enumerate(PAR):
  p,a,b,c=map(F,s.split())
  assert 0<c<1 and b*(1-c)>a*c and p>0
  f=lambda t:HEIGHT*(a+b*t)/(1-c+c*t)
  last=X[4 if omit!=4 else 3]
  gaps=[]
  for j,(x,y)in enumerate(zip(X,Y)):
   if j==omit:continue
   left=power((x-E-last)*p/S)[1]
   right=power((x+E-last)*p/S)[0]
   gaps.extend([y+E-f(left),f(right)-(y-E)])
  assert min(gaps)>F('0.039')
  print('omit',omit+1,'h',float(p),'minimum remaining slack, pixels',float(min(gaps)))
  margins.append(float(min(gaps)))
 return margins
if __name__=='__main__':
 prove()
 print('PASS: every proper subset admits a curve, all five together admit none.')
