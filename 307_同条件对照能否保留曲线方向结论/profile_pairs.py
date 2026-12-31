"""All feasible left, zero and right shifts for actual paired concentration grids."""
from imaging import *
from shift import Z,O,bounds,lines,hull,val,minimum
from bisect import bisect_right
import csv
MODE=['offset','bounded','affine']
TOL=[F(i,100)for i in (5,10,15,21)]
def pinned(c):
 z=c.row[0];L=[Z]+[l-z for l in c.low[1:]];U=[Z]+[h-z for h in c.high[1:]]
 return c._replace(low=L,high=U,floor=max(c.floor if c.floor==0 else Z,max(-u/c.span for u in U),
    max((max(L[1:i+1])-u)/(2*c.span)for i,u in enumerate(U)if i)))
def thresholds(h,a,b):
 den=a.span+b.span
 return [(val(h,b.span/den),0),minimum(h,b.span/(2*a.span+b.span),2*b.span/(a.span+2*b.span),False),minimum(h,Z,O,True)]
def calc(a,b,r,pin):
 lo,hi=bounds(a,b,r)
 if pin:
  # Positive nodes only for cross-pairs. Zero-vs-positive is in each curve floor.
  d=max(a.floor,b.floor);arr=[(d,Z,())]
  for i,j in lo:
   if i*j:
    x=a.low[i]/a.span;y=-b.high[j]/b.span
    if max(x,y)>d:arr.append((x,y-x,()))
  for i,j in hi:
   if i*j:
    x=-a.high[i]/a.span;y=b.low[j]/b.span
    if max(x,y)>d:arr.append((x,y-x,()))
  return thresholds(hull(arr),a,b)
 return thresholds(hull(lines(a,b,lo,hi)),a,b)
def events(a,b):
 # At least one doubling in the intersection of positive measurement ranges.
 L=2*b.x[1]/a.x[-1];R=b.x[-1]/(2*a.x[1])
 assert L<=1<=R
 q=sorted({x/y for x in b.x[1:]for y in a.x[1:]if L<=x/y<=R}|{L,O,R})
 return [x for i,c in enumerate(q)for x in ([(q[i-1]+c)/2,c]if i else [c])]
def single(a,b,null_only=False):
 grid=[O]if null_only else events(a,b)
 curves=[(a,b),(pinned(a),pinned(b))]
 cache=[{},{}];out={}
 for r in grid:
  z=[]
  for pin,(x,y) in enumerate(curves):
   code=tuple(tuple(t)for t in bounds(x,y,r))
   if code not in cache[pin]:cache[pin][code]=calc(x,y,r,pin)
   z.extend(cache[pin][code])
  assert all(z[i]<=z[i+3]for i in range(3))
  assert z[0]>=z[1]>=z[2] and z[3]>=z[4]>=z[5]
  out[r]=z
 return out
def joint(profiles):
 pts=sorted({r for p in profiles for r in list(p)[::2]})
 grids=[list(p)for p in profiles]
 L=max(g[0]for g in grids);H=min(g[-1]for g in grids)
 def at(g,p,r):
  i=bisect_right(g,r)-1
  if g[i]!=r and i%2==0:i+=1
  return p[g[i]]
 out={}
 for i,q in enumerate(pts):
  for r in ([q]if i==0 else [(q+pts[i-1])/2,q]):
   if L<=r<=H:
    out[r]=[max(s)for s in zip(*(at(g,p,r)for g,p in zip(grids,profiles)))]
 return out
def reduce(p):
 return [[min((t[j],r)for r,t in p.items()if (r>1)-(r<1)==sign)for sign in (-1,0,1)]for j in range(6)]
def summary(z):
 return [[ [str(t),n,str(r)]for (t,n),r in q]for q in z]
def value(c):return (F(c[0]),c[1])
def verdict(rec,d,mode=1):
 def options(j):
  return ''.join(s for s,v in zip('L0R',rec[j])if value(v)<=(d,0))
 free,pin=options(mode),options(mode+3)
 assert set(pin)<=set(free)
 if not pin:return 'none'
 if '0'in pin:return 'null'
 if free=='L':return 'left'
 if free=='R':return 'right'
 if pin=='LR':return 'both'
 return 'sensitive'
def write_csv(name,rows):
 with open(name,'w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def main():
 assert __debug__
 out={};modes=['native','field','pool','means'];n=0
 for source in modes:
  out[source]={}
  for k,g in dataset(source).items():
   rec={};js=[]
   for key,kind,a,b in pairs(g):
    p=single(a,b,source=='means');n+=len(p)
    if source=='means':
     rec[key]={'type':kind,'d':[[str(v),m]for v,m in p[O]]}
    else:
     rec[key]={'type':kind,'d':summary(reduce(p))}
     if kind=='paired':js.append(p)
   if js:
    j=joint(js);rec['all']={'type':'joint','d':summary(reduce(j))}
   out[source][k]=rec
   if source in ('field','native'):
    z=[t['d']for t in rec.values()if t['type']=='null']
    D=max(value(v[4][1])[0]for v in z)
    print(k,round(float(100*D),4),[','.join(verdict(v,d)for v in z)for d in TOL[-1:]],( [verdict(rec['all']['d'],q)for q in TOL+[D]] if js else []),flush=True)
 print('cells',n);dump('thresholds.json',out)
if __name__=='__main__':main()
