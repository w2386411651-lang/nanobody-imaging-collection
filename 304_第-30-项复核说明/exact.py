"""Exact calculations for two monotone curves. No numerical optimizer."""
from fractions import Fraction as F
from itertools import combinations
from bisect import bisect_right,bisect_left
from functools import lru_cache
Z=F(0);O=F(1);HALF=F(1,2)
SET=[(F('2.5'),F('.17')),(F(2),F('.21'))]
def readseries(s,mode,side):
 a=[]
 for x,i,p in s['points']:
  x=F(x)
  if mode=='nozero'and not x:continue
  y=list(map(F,p.values()))
  if mode=='mean':y=[sum(y)/len(y)]
  if len(mode)==2:
   if mode[side]not in p:continue
   y=[F(p[mode[side]])]
  a.append((x,min(y),max(y),sum(y)/len(y)))
 return tuple(a)
def inputs(src,j):return tuple(readseries(src[j[t]],j['mode'],i)for i,t in enumerate(['a','b']))
class Curve:
 def __init__(self,raw,pin):
  self.raw=raw
  self.D=max(x[2]for x in raw)-min(x[1]for x in raw)
  assert self.D>0
  self.x=[q[0]for q in raw]
  self.first=next(x for x in self.x if x)
  self.last=self.x[-1]
  self.base=raw[0][3]if pin else raw[0][1]
  assert not pin or self.x[0]==0
  self.pinned=pin
  A=self.D;z=self.base
  self.l=[(l-z)/A if x or not pin else Z for x,l,u,m in raw]
  self.u=[(u-z)/A if x or not pin else Z for x,l,u,m in raw]
  self.pref=[];self.post=[]
  for i in range(len(raw)):
   self.pref.append(max(self.l[:i+1]));self.post.append(min(self.u[i:]))
  self.delta=max([Z]+[(l-u)/2 for l,u in zip(self.pref,self.post) if not pin]+([(max(self.l[1:i+1])-self.u[i])/2 for i in range(1,len(raw))]+[-min(self.u[1:])]if pin else []))
 def endpoints(self,p,q,d):
  # prefix max lower and suffix min upper at endpoints
  w=[]
  for t in (p,q):
   i=bisect_right(self.x,t)-1;j=bisect_left(self.x,t)
   u=self.pref[i]-d
   w.extend([max(Z,u)if self.pinned else u,self.post[j]+d])
  return w
def cuts(A,B):
 lo=2*B.first/A.last;hi=B.last/(2*A.first)
 if lo>hi:return []
 s={lo,hi}
 if lo<=1<=hi:s.add(O)
 for x in A.x:
  if x:s.update(y/x for y in B.x if lo*x<=y<=hi*x)
 t=sorted(s)
 return [v for a,b in zip(t,t[1:])for v in (a,(a+b)/2)]+[t[-1]]
# Each linear function (a,b) means theta*a+(1-theta)*b.
def eval1(f,x):return f[1]+x*(f[0]-f[1])
def add(f,g):return f[0]+g[0],f[1]+g[1]
def neg(f):return -f[0],-f[1]
def pareto(lines):
 seen=None;out=[]
 for a,b in sorted(set(lines),reverse=True):
  if seen is None or b>seen:out.append((a,b));seen=b
 return out
def cross(A,B,r):
 # constraints alpha >= max low, -alpha >= max inv. With pinned zero, only compare positives.
 def bounds(a,b,r):
  L=[];mx=None;i=1 if a.pinned else 0
  for j,x in enumerate(b.x):
   if b.pinned and not x:continue
   while i<len(a.x)and a.x[i]*r<=x:
    mx=a.l[i]if mx is None else max(mx,a.l[i]);i+=1
   if mx is not None:L.append((mx,-b.u[j]))
  return pareto(L)
 return bounds(A,B,r),[(b,a)for a,b in bounds(B,A,1/r)]
def polygon(A,B,r):
 assert A.pinned==B.pinned
 low,inv=cross(A,B,r)
 assert low and inv
 req=pareto(low+inv if A.pinned else [((a+c)/2,(b+d)/2)for a,b in low for c,d in inv])
 return low,inv,req
def domain(A,B,H):
 return A.D/(A.D+B.D*H),A.D/(A.D+B.D/H)
def sublevel(req,l,u,d):
 for a,b in req:
  if a>b:u=min(u,(d-b)/(a-b))
  elif b>a:l=max(l,(d-b)/(a-b))
  elif b>d:return None
  if l>u:return None
 return l,u
def best(lines,l,u,norm=True):
 # min upper envelope, optionally divided by max(theta,1-theta)
 lines=pareto(lines)
 x={l,u}
 if norm and l<=HALF<=u:x.add(HALF)
 for (a,b),(c,d)in combinations(lines,2):
  if a-c==b-d:continue
  xi=(d-b)/(a-c+d-b)
  if l<xi<u:x.add(xi)
 return min((max(eval1(f,q)for f in lines)/(max(q,1-q)if norm else O),q)for q in x)
def cell(A,B,r,pg,H,d):
 if max(A.delta,B.delta)>d:return None
 low,inv,req=pg
 ok=sublevel(req,*domain(A,B,H),d)
 if not ok:return None
 p=max(A.first,B.first/r);q=min(A.last,B.last/r)
 assert q>=2*p
 L,U,R,V=A.endpoints(p,q,d)
 l,u,t,v=B.endpoints(p*r,q*r,d)
 if A.pinned:al=iv=[(Z,Z)]
 else:
  al=[(a-d,b-d)for a,b in low];iv=[(a-d,b-d)for a,b in inv]
 # smallest feasible right - left. alpha eliminated by intersecting intervals.
 m=[(Z,Z),(R-U,Z),(Z,t-u)]
 m.extend(add((R,-u),h)for h in iv)
 m.extend(add((-U,t),h)for h in al)
 # negate the largest feasible right - left
 n=[(L-V,Z),(Z,l-v)]
 n.extend(add((-V,l),h)for h in al)
 n.extend(add((L,-v),h)for h in iv)
 w,x=best(m,*ok);negw,y=best(n,*ok)
 assert 0<=w<=-negw
 return (w,x),(-negw,y)
def support(A,B,r,pg,H,d,pair):
 w,x=pair;g=w*max(x,1-x)
 p=max(A.first,B.first/r);q=min(A.last,B.last/r)
 L,U,R,V=[a*x for a in A.endpoints(p,q,d)]
 l,u,t,v=[a*(1-x)for a in B.endpoints(p*r,q*r,d)]
 if A.pinned:lo=hi=Z
 else:
  lo=max(eval1(a,x)for a in pg[0])-d
  hi=d-max(eval1(a,x)for a in pg[1])
 lo=max(lo,R-u-g,L-v+g)
 hi=min(hi,U-t+g,V-l-g)
 assert lo<=hi
 off=(lo+hi)/2
 left=max(L,off+l,R-g,off+t-g)
 right=left+g
 assert left<=min(U,off+u) and right<=min(V,off+v)
 def scaled(C,j,ratio,gain,shift):
  return [(s/ratio,j,i,gain*(C.l[i]-d)+shift,gain*(C.u[i]+d)+shift)if s or not C.pinned else (Z,j,i,Z,Z)for i,s in enumerate(C.x)]
 pts=sorted(scaled(A,0,O,x,Z)+scaled(B,1,r,1-x,off))
 fits=[[],[]];prev=None
 for u,j,i,b,e in pts:
  y=max(v for s,_,_,v,_ in pts if s<=u)
  if u>=p:y=max(y,left)
  if u>=q:y=max(y,right)
  assert b<=y<=e
  if u==p:assert y==left
  if u==q:assert y==right
  C=[A,B][j]
  raw=(y-[Z,off][j])*C.D/[x,1-x][j]+C.base
  assert C.raw[i][1]-d*C.D<=raw<=C.raw[i][2]+d*C.D
  if C.pinned and u==0:assert raw==C.base
  fits[j].append(str(raw))
 beta=A.D*(1-x)/(B.D*x)
 assert 1/H<=beta<=H
 return dict(r=str(r),W=str(w),beta=str(beta),alpha=str(A.base-beta*B.base+off*A.D/x),fit=fits,fold=str(q/p))
def critical(A,B,pg,H):
 return max(A.delta,B.delta,best(pg[2],*domain(A,B,H),False)[0])
def flatcritical(A,B,r,H):
 # collapse the overlap, retaining the within-curve inequalities as well.
 p=max(A.first,B.first/r);q=min(A.last,B.last/r)
 def fold(C,r):
  return Curve(tuple((p*r if p*r<=x<=q*r else x,l,u,m)for x,l,u,m in C.raw),C.pinned)
 a,b=fold(A,O),fold(B,r)
 # All points in a tie are both before and after each other.
 def within(c):
  v=c.delta
  for j,u in enumerate(c.u):
   if c.x[j]==0 and c.pinned:continue
   k=bisect_right(c.x,c.x[j])
   v=max(v,(max(c.l[int(c.pinned):k])-u)/2)
  return v
 return max(within(a),within(b),critical(a,b,polygon(a,b,r),H))
def category(rs,ok):
 v={-1 if r<1 else 1 if r>1 else 0 for r,b in zip(rs,ok)if b}
 return 'none' if not v else 'same'if 0 in v else 'both'if len(v)>1 else 'left'if -1 in v else 'right'
def trial(raw,threshold=False):
 pin=all(row[0][0]==0 for row in raw)
 A,B=[Curve(t,False)for t in raw];R=cuts(A,B)
 assert R and O in R
 C,D=[Curve(t,pin)for t in raw]if pin else [A,B]
 free=[polygon(A,B,r)for r in R]
 pg=[polygon(C,D,r)for r in R]if pin else free
 out=[]
 for H,d in SET:
  f=[max(A.delta,B.delta)<=d and sublevel(p[2],*domain(A,B,H),d)!=None for p in free]
  c=[cell(C,D,r,p,H,d)for p,r in zip(pg,R)]
  valid=[x!=None for x in c]
  flat=[m and v[0][0]==0 for m,v in zip(valid,c)]
  assert all(not ok or g for ok,g in zip(valid,f))
  cat=category(R,f)
  obj=dict(H=str(H),d=str(d),free=cat,fit=category(R,valid),plateau=category(R,flat),hit=cat in ['left','right']and any(flat),
      mask=''.join('3'if w else '2'if v else '1'if u else '0'for u,v,w in zip(f,valid,flat)))
  if any(valid):
   for s,j in [('min',0),('max',1)]:
    i=min(((-1 if j else 1)*v[j][0],k)for k,v in enumerate(c)if v)[1]
    obj[s]=support(C,D,R[i],pg[i],H,d,c[i][j])
   obj['range']=[[str(v[0][0]),str(v[1][0])]for v in c if v]
  if threshold:
   df=[critical(A,B,p,H)for p in free];dp=[critical(C,D,p,H)for p in pg]
   dz=[flatcritical(C,D,r,H)for r in R]
   assert f==[x<=d for x in df]and valid==[x<=d for x in dp]and flat==[x<=d for x in dz]
   a=R.index(O)
   assert all((r>=O and e>=dz[-1])or(r<=O and e>=dz[0])for r,e in zip(R,dz))
   assert all(u>=v for u,v in zip(dz[a:],dz[a+1:]))and all(u<=v for u,v in zip(dz[:a],dz[1:a+1]))
   spec=dict(free_any=min(df),pin_any=min(dp),same=df[a],pin_same=dp[a],leftmost=dz[0],rightmost=dz[-1],not_right=min(df[:a+1]),not_left=min(df[a:]))
   obj['threshold']={k:str(v)for k,v in spec.items()}
   obj['delta_all']=[list(map(str,v))for v in [df,dp,dz]]
  out.append(obj)
 return dict(pin=pin,rs=list(map(str,R)),settings=out)
