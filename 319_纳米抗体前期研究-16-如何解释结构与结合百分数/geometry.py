"""Audit fixed-composition explanations. All certificates are computed with rational numbers."""
import csv,json,sys
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
root=Path(__file__).resolve().parent
def read(name):
 with (root/name).open(encoding='utf8') as f:return list(csv.DictReader(f))
def clean(x):
 if isinstance(x,F):return float(x)
 if isinstance(x,dict):return {str(k):clean(v)for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [clean(v)for v in x]
 return x
def dot(a,b):
 assert len(a)==len(b)
 return sum(x*y for x,y in zip(a,b))
def comb(w,X):return [dot(w,r)for r in zip(*X)]
def evalmix(X,U,W,err):
 assert len(W)==len(X) and all(min(v)>=0 and sum(v)==1 for v in W)
 assert all(min(u)>=0 and sum(u[:4])==100 for u in U)
 Y=[comb(w,U)for w in W]
 assert max(abs(y-x)for r,t in zip(Y,X)for y,x in zip(r,t))<=err
 return dict(error=err,endpoints=U,weights=W,fitted=Y)
def twod(X,i,j):
 # Best affine line for two coordinates under independent, equal absolute allowances.
 # For slope m, optimal intercept bisects range of y-m*x.
 # Between pair slopes and zero, range/(1+abs(m)) is monotone or constant.
 slopes={F(0)}|{(b[j]-a[j])/(b[i]-a[i])for a,b in combinations(X,2) if a[i]!=b[i]}
 def dist(m):
  l=[r[j]-m*r[i] for r in X]
  return (max(l)-min(l))/(2*(1+abs(m)))
 z=[r[i]for r in X]
 return min((max(z)-min(z))/2,min(map(dist,slopes)))
def gauss(A,b):
 M=[list(a)+[y]for a,y in zip(A,b)]
 for j in range(len(b)):
  i=next((k for k in range(j,len(M))if M[k][j]),None)
  if i is None:return
  M[i],M[j]=M[j],M[i]
  M[j]=[F(v,M[j][j])for v in M[j]]
  for i in range(len(M)):
   if i!=j:M[i]=[u-M[i][j]*v for u,v in zip(M[i],M[j])]
 return [r[-1]for r in M]
def plane(X,g):
 # Three antipodal pairs exhaust the vertices of the zero-sum unit cube in R^4.
 proof=[]
 for v in [(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1)]:
  options=[]
  for I in combinations(range(6),4):
   coef=gauss(list(zip(*(X[i]for i in I))),v)
   if coef is None:continue
   a=[coef[I.index(i)] if i in I else F(0)for i in range(6)]
   assert sum(a)==0 and comb(a,X)==list(v)
   options.append((sum(map(abs,a)),a))
  z,w=min(options)
  proof.append(dict(v=v,weights=list(map(str,w)),bound=1/z))
 d=min(q['bound']for q in proof)
 n,k=([0,12,26,27],1481) if g=='V' else ([0,48,63,55],4661)
 vec=[-1,-1,1,1]
 Y=[[x+(k-dot(n,r))*s/dot(n,vec) for x,s in zip(r,vec)]for r in X]
 if g=='V':
  def corner(h,t):
   c=F(281+12*h-14*t,15)
   return [h,100-h-t-c,t,c]
  U=[corner(0,0),corner(22,0),corner(0,20)]
  w=[(r[0]/22,r[2]/20) for r in Y]
 else:
  def corner(t,c):
   h=F(139+15*t+7*c,48)
   return [h,100-h-t-c,t,c]
  U=[corner(0,0),corner(20,0),corner(0,60)]
  w=[(r[2]/20,r[3]/60)for r in Y]
 a=evalmix(X,U,[[1-x-y,x,y]for x,y in w],d)
 assert Y==a['fitted']
 return dict(**a,lower=proof,normal=n,rhs=k)
def line(X,g,ordered):
 if g=='V':
  # d^2 -21d +35 >=0 below the smaller root. Enclose by two rationals.
  L=F('1.825324213551');d=F('1.825324213552')
  poly=lambda x:x*x-21*x+35
  assert poly(L)>0>poly(d)
  assert [(r[0],r[3])for r in X[::1] if r in [X[0],X[4],X[5]]]==[(1,10),(5,22),(10,20)]
  p=(10-d)/(20-d);t=(2*d-1)/9
  def profile(x):return [10-d-p*x,65+d+(1-t)*x,5-d+t*x,20+d-(1-p)*x]
  x=[20-d,5/t,F(14),F(9),F(3),F(0)]
 elif not ordered:
  L=d=twod(X,2,3)
  assert d==F(9,4)
  def profile(x):
   h=6+F(18,100)*x;t=F(19,4)+x/15;c=F(41,4)+x
   return [h,100-h-t-c,t,c]
  x=[F(0),F(15,4),F(53,4),F(15),F(15,2),F(15)]
 else:
  # Monotone in either direction entails one of the two violations in the sheet column.
  L=d=min(max(a[1]-b[1]for a,b in combinations(X,2)),max(b[1]-a[1]for a,b in combinations(X,2)))/2
  assert d==F(7,2)
  def profile(x):
   h=5+F(2,15)*x;s=F(161,2)-x;t=F(13,2)-x/10
   return [h,s,t,100-h-s-t]
  x=list(map(F,[0,'5.5',15,15,15,18]))
 if ordered:assert x==sorted(x)or x==sorted(x,reverse=True)
 U=[profile(x[0]),profile(x[-1])]
 t=[(v-x[0])/(x[-1]-x[0])for v in x]
 return dict(**evalmix(X,U,[[1-q,q]for q in t],d),lower=L)
def anchored(X,A,g,fix):
 # The observed activity, divided by 100, is imposed as the mixing weight.
 W=[[x/100,1-x/100]for x in A]
 if g=='V' and not fix:
  U=[[F(x,2333)for x in v]for v in [[0,188185,19750,25365],[35550,118685,0,79065]]]
  d=F(5555,2333)
  # Sum of weighted (observation-fitted) residuals. Coefficients after
  # eliminating the two sum constraints are nonnegative on U[0][0],U[1][2].
  dual=[(5,3,-825),(1,2,730),(3,1,900),(4,3,1725),(5,0,486)]
 elif g=='V':
  U=[X[0],[F(251,18),F(883,18),F(7,4),F(141,4)]]
  d=F(21,8);dual=[(1,2,19),(4,2,-5)]
 elif not fix:
  U=[list(map(F,['11.25','73.75','.75','14.25'])),[F(0),F('46.25'),F(127,6),F(391,12)]]
  d=F(25,4);dual=[(0,1,1),(2,1,-2),(4,1,1)]
 else:
  U=[X[0],[F(55,6),F(95,3),F(107,6),F(124,3)]]
  d=F(25,3);dual=[(2,1,-2),(4,1,1)]
 b=sum(r*X[i][j]for i,j,r in dual)
 for k in (0,1):
  c=[sum(r*W[i][k]for i,t,r in dual if t==j)for j in range(4)]
  b-=dot(c,X[0])if fix and k==0 else 100*max(c)
 assert b/sum(abs(t)for i,j,t in dual)==d
 return dict(**evalmix(X,U,W,d),dual_zero_based=dual)
def joint_table(Z):
 # Additional test where the activity is another affine coordinate, not a weight.
 d=twod(Z,3,4);assert d==F(94,49)
 x=list(map(F,['10.5',9,8,'5.1',2*d-2,0]))
 def fun(z):return [10-d-F(23,30)*z,65+d+(1+F(23,30)-F(5,9))*z,5-d+F(5,9)*z,20+d-z,50+d+F(40,9)*z]
 q=evalmix(Z,[fun(x[0]),fun(x[-1])],[[u/x[0],1-u/x[0]]for u in x],d)
 # A second construction with activity at the reference fixed to 100.
 z=[F(i,48)for i in [0,8,14,26,40,48]]
 r=evalmix(Z,[[0,F('80.2'),9,F('10.8'),100],[8,67,3,22,52]],[[1-u,u]for u in z],F(2))
 return dict(free=q,reference100_upper=r)
def leave(X):
 # Post hoc sensitivity to a whole mistranscribed row. Row IDs start at 1.
 d0=[(6,3,-825),(2,2,730),(4,1,900),(5,3,1725),(6,0,486)]
 duals=[d0,[(6,3,-6050),(3,2,5475),(4,1,6600),(5,3,12650),(6,0,3564)],d0,[(2,3,-3),(6,3,-7),(5,3,10)],[(4,2,-90),(2,2,73)],[(5,2,-45),(2,2,31)]]
 out={}
 for q,D in enumerate(duals,1):
  assert all(i!=q for i,j,u in D)
  a=X[0 if q!=1 else 1];b=X[-1 if q!=6 else -2]
  f=2*(a[-1]-b[-1]-1)
  n=sum(abs(u) for i,j,u in D)
  delta=sum(abs(u)*abs(a[j]-b[j])for i,j,u in D)
  y=sum(u*X[i-1][j]for i,j,u in D)
  for h in (0,1):
   y-=max(sum(u*abs(100*h-X[i-1][-1])for i,j,u in D if j==t) for t in range(4))
  d=(y*f-delta)/(n*(f+2))
  rowset=[z for idx,z in enumerate(X,1)if idx!=q]
  e=max(twod(rowset,i,j)for i,j in combinations(range(4),2))
  assert d>2 and e>=F(3,2)
  out[q]=dict(dual_row1_col0=D,activity_fixed_lower=y/n,activity_rounding_lower=d,pair_lower=e)
 return out
def frontier(Z):
 # Post hoc sharp trade-off for one common affine coordinate. e is the
 # activity allowance, d the structural allowance, both in percentage points.
 assert [r[3:] for r in Z]==[[10,100],[11,90],[14,88],[18,73],[22,62],[20,50]]
 def case(e):
  d=F(47,20)-F(9,40)*e
  s=(10-2*d)/23
  def line_at(x):
   return [10-d-(s-F(1,10))*x,65+d+s*x,5-d+F(1,8)*x,20+d-F(9,40)*x,50+e+x]
  xx=[50-e,F(40),38-2*e,F(23),12-2*e,F(0)]
  U=[line_at(xx[0]),line_at(0)]
  W=[[x/xx[0],1-x/xx[0]]for x in xx]
  Y=[comb(w,U)for w in W]
  assert Y==[line_at(x)for x in xx] and all(0<=min(w)<=max(w)<=1 for w in W)
  assert (22-20+9*(12-2*e)/40)/2==d
  slack=[]
  for r,y in zip(Z,Y):
   assert sum(y[:4])==100
   for j,z in enumerate(y):
    err=d if j<4 else e
    slack.extend([z,100-z,err-(z-r[j]),err+(z-r[j])])
  assert min(slack)>=0
  return dict(allow_activity=e,allow_composition=d,endpoints=U,weights=W,fitted=Y),slack
 end=F(11,6)
 # Each slack is quadratic or linear. Check its three Bernstein coefficients.
 proof=[]
 for a,m,b in zip(*(case(z)[1]for z in [F(0),end/2,end])):
  mid=2*m-(a+b)/2
  assert min(a,mid,b)>=0
  proof.append([a,mid,b])
 return dict(range_max=end,slacks=len(proof),cases=[case(e)[0]for e in [F(0),F(1,2),F(14,9),end]])
def results():
 out={}
 for g in 'VG':
  Z=[[F(r[k])for k in ['helix','sheet','turn','coil','activity']]for r in read('reported.csv') if r['group']==g]
  X=[r[:4]for r in Z];A=[r[-1]for r in Z]
  assert all(sum(r)==100 for r in X)
  p=plane(X,g)
  q=line(X,g,False);s=line(X,g,True)
  # A point lies in all allowed boxes iff the coordinate intersections are
  # nonempty and their sum interval contains 100.
  lo=[max(col)for col in zip(*X)];hi=[min(col)for col in zip(*X)]
  e=max((a-b)/2 for a,b in zip(lo,hi))
  assert sum(max(0,a-e)for a in lo)<=100<=sum(a+e for a in hi)
  out[g]=dict(single=e,plane=p,line=q,line_ordered=s,activity_weight=anchored(X,A,g,False),
            reference_fixed=anchored(X,A,g,True),projections={str(i)+str(j):twod(Z,i,j) for i,j in combinations(range(5),2)})
  if g=='V':
   out[g]['joint']=joint_table(Z)
   out[g]['frontier']=frontier(Z)
   out[g]['leave_one']=leave(Z)
   # If activities move by at most 0.5, the first and last weights differ
   # by at least 0.49. Use their structural change to bound each slope.
   dual=out[g]['activity_weight']['dual_zero_based']
   norm=sum(abs(v)for i,j,v in dual)
   delta=sum(abs(v)*abs(X[0][j]-X[5][j])for i,j,v in dual)
   assert delta==46464 and norm==4666 and A[0]-A[5]==50
   out[g]['activity_rounding_lower']=(98*out[g]['activity_weight']['error']-delta/norm)/100
 return clean(out)
if __name__=='__main__':
 data=results()
 for g,x in data.items():print(g,x['single'],*[x[k]['error'] for k in ['plane','line','line_ordered','activity_weight','reference_fixed']])
 p=root/'geometry.json'
 if '--save' in sys.argv:p.write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
 assert data==json.loads(p.read_text('utf8'))
 print('PASS exact certificates')
