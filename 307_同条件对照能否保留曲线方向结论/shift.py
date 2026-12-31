"""Exact inversion of paired ordered responses with positive vertical rescaling."""
from read_cftr import load,dump,overlaps,F,Path,json
from itertools import groupby
from collections import namedtuple
import csv
Z=F(0); O=F(1)
MODES=['raw','offset','bounded','affine']
GRID=[F(x,100)for x in (0,1,2,5,10)]
ORDER=['A_D12','A_T2a','A_T27','A_T4','A_T8','A_G3a','S_T2a','S_D12','S_T27']
Curve=namedtuple('Curve','x row low high span floor')
def curve(rows):
 x=[F(i[0])for i in rows];row=[i[1]for i in rows]
 l,u=map(list,zip(*(sorted(map(F,i[2]))for i in rows)))
 D=max(u)-min(l);assert D>0 and x[0]==0 and x==sorted(set(x))
 floor=max([Z]+[(max(l[:j+1])-v)/(2*D)for j,v in enumerate(u)])
 return Curve(x,row,l,u,D,floor)

def blocks(data,k):
 p=[tuple(curve(data[f'{k}_{j}_{side}'])for side in 'BC')for j in '123']
 for a,b in p:assert a.x==b.x
 return p
def cells(p):
 q=sorted({y/x for a,b in p for y in b.x[1:]for x in a.x[1:]})
 last=Z
 for s in q:
  yield last,s,(last+s)/2
  yield s,s,s
  last=s
 yield last,None,last*2

def bounds(a,b,r):
 lo=[];hi=[]
 for j,y in enumerate(b.x):
  ii=[i for i,x in enumerate(a.x)if x*r<=y]
  pp=[i for i,x in enumerate(a.x)if x*r>=y]
  if ii:lo.append((max(ii,key=a.low.__getitem__),j))
  if pp:hi.append((min(pp,key=a.high.__getitem__),j))
 return lo,hi

def lines(a,b,lo,hi):
 # Each line is d >= c + m*t, t = beta*DC/(DB+beta*DC).
 out=[(max(a.floor,b.floor),Z,())]
 for i,j in lo:
  for p,q in hi:
   c=(a.low[i]-a.high[p])/(2*a.span)
   e=(b.low[q]-b.high[j])/(2*b.span)
   if max(c,e)>out[0][0]:out.append((c,e-c,(i,j,p,q)))
 return out

def hull(lines):
 z=[]
 for m,g in groupby(sorted(lines,key=lambda v:v[1]),key=lambda v:v[1]):
  c,_,ids=max(g,key=lambda v:v[0])
  while z:
   u,s,_,left=z[-1]
   cross=(u-c)/(m-s)
   if left is None or cross>left:break
   z.pop()
  z.append((c,m,ids,cross if z else None))
 return z

def val(h,t):
 return max(c+m*t for c,m,*_ in h)
def minimum(h,L,R,strict):
 pts=sorted({L,R}|{left for c,m,idx,left in h if left is not None and L<left<R})
 vals=[val(h,t)for t in pts];d=min(vals)
 opt=[x for x,y in zip(pts,vals)if y==d];t=(opt[0]+opt[-1])/2
 return d, int(strict and t in (Z,O))
def solve(a,b,r):
 lo,hi=bounds(a,b,r)
 den=a.span+b.span;floor=max(a.floor,b.floor)
 raw=max([floor]+[(a.low[i]-b.high[j])/den for i,j in lo]+[(b.low[j]-a.high[i])/den for i,j in hi])
 h=hull(lines(a,b,lo,hi))
 offset=val(h,b.span/den)
 bounded=minimum(h,b.span/(2*a.span+b.span),2*b.span/(a.span+2*b.span),False)
 affine=minimum(h,Z,O,True)
 assert (raw,0)>=(offset,0)>=bounded>=affine>=(floor,0)
 return dict(zip(MODES,[(raw,0),(offset,0),bounded,affine]))

def profile(p):
 cache=[{}for _ in p]
 rows=[]
 for l,u,r in cells(p):
  vals=[]
  for cache1,(a,b)in zip(cache,p):
   lo,hi=bounds(a,b,r);key=tuple(lo),tuple(hi)
   if key not in cache1:cache1[key]=solve(a,b,r)
   vals.append(cache1[key])
  rows.append((l,u,r,vals))
 return rows
def group(rows,mode,sub=(0,1,2)):
 return [(l,u,r,max(vals[j][mode]for j in sub))for l,u,r,vals in rows]
def ranges(g,thr):
 out=[];start=None
 for i,(l,u,r,t) in enumerate(g):
  ok=t<=thr
  if ok and start is None:start=i
  if start is not None and (not ok or i==len(g)-1):
   end=i if ok else i-1
   x,y=g[start][:2];v,w=g[end][:2]
   out.append([str(x),x==y,str(w)if w is not None else None,v==w])
   start=None
 return out
def fmt(x):
 if x is None:return '∞'
 y=F(x)
 if y.denominator==1:return str(y)
 return f'{float(y):.6g}'
def show(rr):
 def span(p):
  l,a,u,b=p
  if l==u:return '{'+fmt(l)+'}'
  f,g=fmt(l),fmt(u)
  if f==g:return '≈'+f+'*'
  return ('['if a else '(')+f+', '+g+(']'if b else ')')
 return ' ∪ '.join(map(span,rr)) or '∅'
def percent(x):return round(100*float(x),8)
def summary(rows,mode,p):
 g=group(rows,mode);free=max(min(z[-1]for z in group(rows,mode,[j]))for j in range(3))
 floor=max(c.floor for block in p for c in block)
 shared=min(t for l,u,r,t in g);null=next(t for l,u,r,t in g if r==1)
 assert (floor,0)<=free<=shared<=null
 return {'floor':str(floor),'free':[str(free[0]),free[1]],'joint':[str(shared[0]),shared[1]],'null':[str(null[0]),null[1]],
 'best':ranges(g,(shared[0],0)),'grid':{str(int(100*d)):ranges(g,(d,0))for d in GRID}}
