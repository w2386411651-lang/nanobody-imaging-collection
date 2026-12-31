"""Exact rational horizontal uncertainty and small-integer demonstrations."""
from fractions import Fraction as F
import itertools,math,json
from pathlib import Path
from exact import add,scale,sub,product,bounds,val
def single(x,l,u,r):
 # At x_i(1+r) a lower constraint, x_i(1-r) an upper constraint.
 low=[];high=[];other=[]
 for i,j in itertools.product(range(len(x)),repeat=2):
  R=x[i]*(1+r);L=x[j]*(1-r)
  a=l[i]-u[j];b=l[i]*R-u[j]*L
  if R==L:other.append((a,b))
  elif R>L:low.append((a/(R-L),b/(R-L)))
  else:high.append((a/(R-L),b/(R-L)))
 for (a,b),(c,d) in itertools.product(low,high):
  other.append((a-c,b-d))
 k1=F(0);k2=None
 for a,b in other:
  if a==0 and b>0:return
  if a>0:k2=-b/a if k2 is None else min(k2,-b/a)
  if a<0:k1=max(k1,-b/a)
  if k2 is not None and (k2<k1 or k2<=0):return
 k=k1+1 if k2 is None else (k1+k2)/2
 b=max(a*k+t for a,t in low)
 a=max(t*(k+z*(1+r))-b*z*(1+r)for t,z in zip(l,x))
 assert b*k>a and k>0
 return a/k,b-a/k,k
def dual(z,y):
 # Signed weights on LULU with largest valid positive bound from a quadratic direction.
 w=[]
 for i,t in enumerate(z):
  den=math.prod(t-s for s in z if s!=t)
  w.append(scale([t*t,2*t,F(1)],1/den))
 p=[F(0)]
 for a,b in zip(w,y):p=add(p,scale(a,b))
 if len(p)>2 and p[2]>0 and p[1]<0:
  k=-p[1]/(2*p[2])
  if val(p,k)<0:return [val(v,k)for v in w]
 for k in [F(1,10**8),F(1),F(10**8)]:
  if val(p,k)<0:return [val(v,k)for v in w]
def width(x,l,u):
 lo=F(0);hi=F(1,2)
 assert single(x,l,u,hi)
 for _ in range(23):
  c=(lo+hi)/2
  if single(x,l,u,c):hi=c
  else:lo=c
 a,b,k=single(x,l,u,hi)
 for idx in itertools.combinations(range(len(x)),4):
  z=[x[i]*(1+lo if j%2==0 else 1-lo)for j,i in enumerate(idx)]
  if z!=sorted(set(z)):continue
  w=dual(z,[l[i]if j%2==0 else u[i]for j,i in enumerate(idx)])
  if w:return dict(lo=str(lo),hi=str(hi),idx=idx,w=list(map(str,w)),curve=list(map(str,[a,b,k])))
 raise ArithmeticError('no lower certificate')
def plain(z,y):
 # Seek the first small total integer weight giving >= 90% of the certified lower bound.
 x1,x2,x3=z[1:]
 assert z[0]==0
 best=F(0);weights=None
 for total in range(2,180):
  for a in range(1,total):
   c=total-a
   for b in range(1,total):
    d=total-b
    w=[-a,b,-c,d]
    dv=-sum(t*q for q,t in zip(w,y))
    if dv<=2*total*best:continue
    A=b*x1-c*x2+d*x3
    B=b*x1*(x2+x3)-c*x2*(x1+x3)+d*x3*(x1+x2)
    C=a*x1*x2*x3
    if A>0 and (B>=0 or B*B<4*A*C):
     best=dv/(2*total);weights=w
  if best>=target:return dict(w=weights,guarantee=str(best))
 raise ArithmeticError()
def check(z,y,w):
 assert len(w)==4 and sum(w)==0 and w[0]<0<w[1] and w[2]<0<w[3] and z==sorted(set(z))
 top=[F(0)]
 for i,t in enumerate(z):
  g=[-w[i]]
  for j,v in enumerate(z):
   if i!=j:g=product(g,[v,F(1)])
  top=add(top,g)
 c,b,a=top
 assert a==sum(v*e for v,e in zip(w,z))>0
 assert c>=0 and (b>=0 or b*b<=4*a*c)
 gap=-sum(v*e for v,e in zip(w,y))
 assert gap>0
 return gap/sum(map(abs,w))
def verify(data,ans):
 for name,v in ans.items():
  x,l,u=[[F(q)for q in data[name][c]]for c in ['x','l','u']]
  r,s=F(v['lo']),F(v['hi'])
  assert 0<=r<s<1 and s-r<=F(1,10**7)
  a,b,k=map(F,v['curve'])
  def f(t):return a+b*t/(k+t)
  assert b>0 and k>0
  for t,p,q in zip(x,l,u):
   assert f(t*(1-s))<=q and f(t*(1+s))>=p
  z=[x[i]*(1+r if j%2==0 else 1-r)for j,i in enumerate(v['idx'])]
  y=[l[i]if j%2==0 else u[i]for j,i in enumerate(v['idx'])]
  check(z,y,list(map(F,v['w'])))
  if 'plain'in v:
   p=v['plain']
   assert check([x[i]for i in p['idx']], [l[i]if j%2==0 else u[i]for j,i in enumerate(p['idx'])], p['w'])==F(p['guarantee'])
if __name__=='__main__':
 d=json.loads(Path('data.json').read_bytes());R=json.loads(Path('results.json').read_bytes())
 out={}
 for name in ('G1','G2','G1__omit_5','G2__omit_14'):
  x,l,u=[[F(q)for q in d[name][c]]for c in ['x','l','u']]
  v=out[name]=width(x,l,u)
  print(name,float(F(v['lo'])),float(F(v['hi'])),v['idx'])
  if '__'not in name:
   ix=[i for i,q in enumerate(R[name]['mix']['weights'])if abs(F(q))>F(1,10**7)]
   target=F(9,10)*F(R[name]['mix']['lo'])
   v['plain']=dict(idx=ix,**plain([x[i]for i in ix],[l[i]if j%2==0 else u[i]for j,i in enumerate(ix)]))
   print(v['plain'])
 verify(d,out)
 Path('horizontal.json').write_bytes((json.dumps(out,indent=1)+'\n').encode())
