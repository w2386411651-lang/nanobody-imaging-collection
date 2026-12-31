"""Stand-alone verification of feasible endpoints and of continuous exclusion.
No optimization, array library, or numerical fitting code is imported.
All JSON numbers mean their stated decimal values. Python 3.12.
"""
from pathlib import Path
import sys, json, csv, hashlib
from decimal import Decimal as D,getcontext
getcontext().prec=85
if not __debug__:raise RuntimeError('Use normal Python with assertions on.')
S=10**42
class I:
 __slots__=('l','h')
 def __init__(self,l,h=None):self.l=l;self.h=l if h is None else h
 def __add__(u,v):return I(u.l+v.l,u.h+v.h)
 def __neg__(u):return I(-u.h,-u.l)
 def __sub__(u,v):return I(u.l-v.h,u.h-v.l)
 def __mul__(u,v):
  a,b,c,d=u.l,u.h,v.l,v.h
  vals=(a*c,a*d,b*c,b*d)
  return I(min(vals)//S,-((-max(vals))//S))
 def __truediv__(u,v):
  assert v.l>0
  a,b=u.l*S,u.h*S
  return I(a//(v.h if a>=0 else v.l),-((-b)//(v.l if b>=0 else v.h)))
def val(x):
 a,b=D(x).as_integer_ratio()
 return I((a*S)//b,-((-a*S)//b))
O=I(0);U=I(S);HALF=val('0.5');K=val('273.15');floor=val('1e-7')
def sigmoid(t):
 def point(n):
  assert abs(n)<500*S
  # exp(-|n/S|) <= 1. Decimal.exp is correctly rounded to 85 significant digits.
  # Use a deliberately wider one-unit outward padding at 42 decimal places.
  z=(-D(abs(n))/S).exp()
  k=int(z*S)
  y=U/(U+I(max(k-1,0),k+1))
  return y if n>=0 else U-y
 return I(point(t.l).l,point(t.h).h)
def read(p):return json.loads(Path(p).read_bytes(),parse_float=D)
source=Path('portable.json')
records=read(source)
def check(record,pr):
 n=record['n'];name=pr['kind'];d=val('.01'if name=='fixed'else record['tol'])
 assert record['id']==pr['id']and name=='full' and not pr.get('empty')
 ids=set();xx=[None]*n;xx[0]=record['left'];xx[-1]=record['right'];Y=[None]*(3*n)
 for k,j,t,v in record['points']:
  assert 0<=j<n and 0<=k<3 and (xx[j]==None or xx[j]==t)
  assert record['left']<=t<=record['right']
  xx[j]=t;ids.add(k*n+j)
  Y[k*n+j]=val(v) if k<2 else val(v[0])/val(v[1])
  assert Y[k*n+j].l>0
 record['X']=xx;H=val(record['H0'])
 X={i:val(t)+K for i,t in enumerate(xx)if t!=None}
 h={i:(x-X[0])/(X[n-1]-X[0]) for i,x in X.items()};u={i:U-v for i,v in h.items()}
 Y=Y
 upper=U+d;lower=U-d;cache={}
 def base(row):
  if row in cache:return cache[row]
  j,r=divmod(row,n);k,sign=divmod(j,2)
  ident=k*n+r;assert ident in ids
  v=Y[ident]*(upper if sign else lower)
  if k==0:V=[u[r],h[r],O,O];C=floor-v
  elif k==1:V=[O,O,u[r],h[r]];C=floor-v
  else:V=[-u[r]*v,-h[r]*v,u[r],h[r]];C=floor*(U-v)
  if not sign:V=[-c for c in V];C=-C
  cache[row]=V,C
  return V,C
 def check_inner(sol):
  assert D('.5')<=sol['k']<=2 and record['X'][0]<=sol['m']<=record['X'][-1]
  assert min(sol['coef'])>=D('1e-7')
  a,b,c,e,f,g,j,k=map(val,sol['coef'])
  M=val(sol['m'])+K;rate=H*val(sol['k'])
  for r in set(t%n for t in ids):
   p=sigmoid(rate*(X[r]-M)/(M*X[r]))
   def pred(l1,r1,l2,r2):
    return (U-p)*(l1*u[r]+r1*h[r])+p*(l2*u[r]+r2*h[r])
   y=pred(a,b,c,e);z=pred(f,g,j,k)
   for q,w in [(r,y),(r+n,z),(r+2*n,z/y)]:
    if q in ids:
     assert (w-lower*Y[q]).l>0 and (upper*Y[q]-w).l>0,(pr['id'],name,'inner',q)
 used=set();parts=0;gap=D(0)
 assert len(pr['sides'])==2
 for s,side in zip((-1,1),pr['sides']):
  ext=record['X'][0 if s<0 else -1]
  if not pr.get('empty'):
   check_inner(side['inner'])
   assert not side['fail']
   diff=s*(side['outer']-side['inner']['m'])
   assert 0<=diff<D('.1')
   gap=max(gap,diff)
  if not side['parts']:
   assert side['outer']==ext
   continue
  prev=D('.5')
  for cut,aa,bb,rows in side['parts']:
   assert aa==prev and aa<bb<=D(2)
   assert (cut-side['outer'])*s<=0 and record['X'][0]<=cut<=record['X'][-1]
   prev=bb;parts+=1
   a,b=val(aa),val(bb);m=(a+b)*HALF;T=val(cut)+K
   Y0=[0]*10;Y1=Y0.copy();Y2=Y0.copy()
   for j,f,g in rows:
    assert f>=0 and g>=0 and 0<=j<6*n
    used.add(j//(2*n)*n+j%n)
    r=j%n;v,c=base(j);rate=H*(X[r]-T)/(X[r]*T)
    if s==1:rate=-rate
    center=sigmoid(rate*m);slope=rate*center*(U-center)
    def minor(t):
     p=sigmoid(rate*t);tangent=center+slope*(t-m)
     def term(y,l,h):return I(min((y*l).l,(y*h).l))
     return [term(y,U-p,U-tangent)for y in v]+[term(y,p,tangent)for y in v+[c]]+[c]
    L=minor(a);R=minor(b);f=val(f);g=val(g)
    for i,(l,r)in enumerate(zip(L,R)):
     Y0[i]+=(f*l).l;Y1[i]+=(g*r).l;Y2[i]+=(f*r).l+(g*l).l
   for w in [Y0,Y1,Y2]:
    assert min(w)>=0 and w[-1]>0,(pr['id'],name,s,aa,bb,'negative Bernstein coefficient',w)
  assert prev==D('2')
 if pr.get('empty'):
  assert pr['sides'][0]['outer']>=pr['sides'][1]['outer']
 assert ids==used
 return (name,record['id'],len(used),parts,str(gap))
def main():
 assert len(records)==94
 rows=[]
 for i,(r,p)in enumerate(records,1):
  assert i==r['id']
  a=check(r,p);s,t=p['sides']
  rows.append([r['id'],r['group'],a[2],a[3],s['outer'],s['inner']['m'],t['inner']['m'],t['outer']])
 with open('portable_bounds.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.writer(f,lineterminator='\n')
  w.writerow('id group saved segments min_outer min_inner max_inner max_outer'.split())
  w.writerows(rows)
 print('Checked 94 interval enclosures with only the retained readings, metadata, endpoints and nonnegative weights.')
if __name__=='__main__':main()
