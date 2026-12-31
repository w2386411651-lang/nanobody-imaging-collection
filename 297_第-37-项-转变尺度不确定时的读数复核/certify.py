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
source=Path('source/observations.json')
assert hashlib.sha256(source.read_bytes()).hexdigest()=='9fb44799a2e20092819a780c3a2e8954e36c8d0170a06899a55162e962c6e79d'
records=read(source)
def check(record,pr):
 n=record['n'];name=pr['kind'];d=val('.01'if name=='fixed'else record['tol'])
 assert record['id']==pr['id']and name in ['full','fixed','sel','nine']
 ids=set(record[name])if name in ['sel','nine']else set(range(3*n))
 H=val(record['H0']);x=list(map(val,record['X']));A=list(map(val,record['A']));B=list(map(val,record['B']))
 X=[v+K for v in x];h=[(v-x[0])/(x[-1]-x[0]) for v in x];u=[U-t for t in h]
 ratios=[b/a for a,b in zip(A,B)]
 Y=A+B+ratios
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
 return (name,record['id'],len(used),parts,str(gap))
def main():
 out=[]
 files=sorted(Path('final').glob('*.json'))
 for p in files:
  sol=read(p)
  try:out.append(check(records[sol['id']-1],sol))
  except AssertionError as e:
   print('Check failed',p,e,flush=True);raise
  if len(out)%75==0:print('Checked',len(out),flush=True)
 assert {(a,b)for a,b,*_ in out}=={(m,i)for i in range(1,95)for m in ('full','fixed','sel','nine')}and len(out)==376
 with open('checked.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow('model id readings parts gap'.split());w.writerows(out)
 print('Verified',len(out),'records and',sum(x[3]for x in out),'closed subintervals.')
if __name__=='__main__':main()
