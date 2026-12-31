"""Exact algebraic equality proofs. Uses only standard library. All polynomials in ascending powers."""
from fractions import Fraction as F
from pathlib import Path
import json,itertools,math
def trim(a):
 while len(a)>1 and not a[-1]:a.pop()
 return a
def add(a,b):
 return trim([u+v for u,v in itertools.zip_longest(a,b,fillvalue=F(0))])
def scale(a,t):return trim([b*t for b in a])
def sub(a,b):return add(a,scale(b,-1))
def product(a,b):
 z=[F(0)]*(len(a)+len(b)-1)
 for i,u in enumerate(a):
  for j,v in enumerate(b):z[i+j]+=u*v
 return trim(z)
def der(a):return trim([i*a[i]for i in range(1,len(a))]or[F(0)])
def val(a,x):
 y=0
 for t in reversed(a):y=y*x+t
 return y
def remainder(a,b):
 while len(a)>=len(b):
  a=sub(a,scale([F(0)]*(len(a)-len(b))+b,a[-1]/b[-1]))
 return a
def root(a,k):
 assert len(a)in (2,3)
 L=k*F(99,100);H=k*F(101,100)
 assert val(a,L)>0>val(a,H) and val(der(a),L)<0 and val(der(a),H)<0
 for i in range(72):
  c=(L+H)/2
  if val(a,c)>0:L=c
  else:H=c
 return L,H
def bounds(a,L,H):
 return tuple(sum(c*(L if (c>0)==sgn else H)**i for i,c in enumerate(a))for sgn in [True,False])
def zero(x,l,u,k):
 # Solve for a constant and a nonnegative coefficient at this proposed rational K.
 z=[t/(t+k)for t in x];pairs=list(itertools.combinations(range(len(x)),2))
 lo=max([F(0)]+[(l[j]-u[i])/(z[j]-z[i])for i,j in pairs])
 hi=min((u[j]-l[i])/(z[j]-z[i])for i,j in pairs)
 assert lo<=hi
 A=(lo+hi)/2
 a=max(q-A*t for q,t in zip(l,z))
 assert all(y<=a+A*t<=w for y,w,t in zip(l,u,z))
 return dict(type='zero',a=str(a),A=str(A),K=str(k))
def prove(v,r):
 x,l,u=[[F(q)for q in v[t]]for t in ('x','l','u')]
 k=F(r['single']['terms'][0][0])
 if F(r['mix']['lo'])==0:return zero(x,l,u,k)
 idx=[i for i,q in enumerate(r['mix']['weights'])if abs(F(q))>F(1,10000000)]
 assert len(idx)==4
 # Lower bound N/D, evaluated at its unique stationary point inside a rational bracket.
 s=[-1,1,-1,1]
 j0,j1=idx[:2]
 h=[l[i]if sign<0 else u[i]for i,sign in zip(idx,s)]
 N=[F(0)];D=[F(0)]
 for i,sign,t in zip(idx,s,h):
  den=math.prod(x[i]-x[j]for j in idx if j!=i)
  w=scale([x[i]**2,2*x[i],F(1)],1/den)
  assert den*sign>0
  N=sub(N,scale(w,t));D=add(D,scale(w,sign))
 P=sub(product(der(N),D),product(N,der(D)))
 L,H=root(P,k)
 nl,nu=bounds(N,L,H);dl,du=bounds(D,L,H)
 assert dl>0 and nl>0
 assert F(r['mix']['lo'])<=nl/du<=nu/dl<=F(r['single']['hi'])
 # Y are the scaled contact heights, multiplied by the positive D.
 Y=[add(scale(D,t),scale(N,sign))for sign,t in zip(s,h)]
 A=sub(Y[1],Y[0]);assert bounds(A,L,H)[0]>0
 for i,t in enumerate(x):
  # D*(t+K)*Fitted(t), using the unique single curve through contacts 1,2.
  Z=[t,F(1)]
  V=add(product(Y[0],Z),scale(product(A,[x[j1],F(1)]),(t-x[j0])/(x[j1]-x[j0])))
  low=sub(V,product(sub(scale(D,l[i]),N),Z))
  high=sub(product(add(scale(D,u[i]),N),Z),V)
  for sign,g in [(-1,low),(1,high)]:
   rem=remainder(g,P)
   if i in idx and s[idx.index(i)]==sign:
    assert rem==[F(0)]
   else:assert bounds(rem,L,H)[0]>=0
 return dict(type='four',rows=[v['rows'][i]for i in idx],root_poly=list(map(str,P)),
             bracket=list(map(str,[L,H])),N=list(map(str,N)),D=list(map(str,D)),
             bound=list(map(str,[nl/du,nu/dl])))
if __name__=='__main__':
 if not __debug__:raise ValueError("keep assertions enabled")
 data=json.loads(Path('data.json').read_bytes())
 results=json.loads(Path('results.json').read_bytes())
 out={}
 for k,v in data.items():
  if '__'in k:continue
  if k=='BLI_6':
   assert F(results[k]['mix']['hi'])<F(results[k]['single']['lo'])
   print(k,'separate strict gap')
   continue
  out[k]=q=prove(v,results[k])
  print(k,q['type'],q.get('rows'),float(F(q['bound'][0]))if q.get('bound')else 0.)
 assert len(out)==14
 Path('exact.json').write_bytes((json.dumps(out,indent=1)+'\n').encode())
