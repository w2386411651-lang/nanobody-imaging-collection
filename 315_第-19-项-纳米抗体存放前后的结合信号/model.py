from pathlib import Path
from itertools import product,permutations,combinations
from math import inf,log,exp,isclose,sqrt
import json,csv
ax=json.loads(Path('axes.json').read_bytes())
with open('bands.csv')as f:raw={(r['panel'],r['time'],int(r['rank']),int(r['cut']),int(r['seconds'])):(int(r['top']),int(r['bottom'])) for r in csv.DictReader(f)}
times=[50,80,100,110,115,125,130,150,200,300,400,500,600,700]
def unit(n,t,k=1,e=2.5,cut=32,sec=3):
 a,b=raw[n,str(t),k,cut,sec];q=ax[n]
 return (max(0.,(q['y0']-b-e)/q['yu']),(q['y0']-a+e)/q['yu'])
def pairs(i,t,mode='age',ranks=range(1,8),**kw):
 x,y={'age':('P'+str(i),'L'+str(i)),'fresh':('N','P'+str(i)),'net':('N','L'+str(i))}[mode]
 return [(unit(x,t,k,**kw),unit(y,t,k,**kw),[i,t,k])for k in ranks]
def ratio(v):
 (xl,xh),(yl,yh),who=v
 return yl/xh, yh/xl if xl else inf
def interval(rows):
 low=max((ratio(v)[0],v[2]) for v in rows);hi=min((ratio(v)[1],v[2])for v in rows)
 return low[0],hi[0],max(1.,(low[0]/hi[0])**.25),low[1],hi[1]
def affine(rows):
 lo,hi=0.,inf;a=b=None
 for (x,y,n),(v,w,m) in product(rows,repeat=2):
  # ymin - g xmax <= wmax - g vmin
  dx=x[1]-v[0];dy=y[0]-w[1]
  if dx>0 and dy/dx>lo:lo=dy/dx;a=[n,m]
  if dx<0 and dy/dx<hi:hi=dy/dx;b=[n,m]
  if dx==0 and dy>0:return (inf,-inf,n,m)
 return lo,hi,a,b
def graph(rows,key=lambda k:(k[1],k[2])):
 # interval for log(later/earlier) = row effect + column effect.
 indices=sorted({v[2][0]for v in rows})
 cols={}
 for v in rows:
  a,b=ratio(v);k=v[2]
  cols.setdefault(key(k),[]).append((k[0],log(a) if a else -inf,log(b),k))
 d={(i,j):inf for i,j in product(indices,repeat=2)};why={}
 for col in cols.values():
  for i,l,h,k in col:
   for j,l2,h2,k2 in col:
    if h-l2<d[j,i]:d[j,i]=h-l2;why[j,i]=[k,k2]
 m=0.;w=[]
 for n in range(1,len(indices)+1):
  for perm in permutations(indices,n):
   nodes=list(zip(perm,perm[1:]+perm[:1]))
   need=-sum(d[p]for p in nodes)/(4*n)
   if need>m:m=need;w=[why[p]for p in nodes]
 a={i:0 for i in indices}
 for _ in indices:
  for (j,i),v in d.items():a[i]=min(a[i],a[j]+v+4*m)
 a={i:t-a[indices[0]]for i,t in a.items()};b={};fixed=[]
 for z,col in cols.items():
  lo=max(l-a[i]-2*m for i,l,h,k in col)
  hi=min(h-a[i]+2*m for i,l,h,k in col)
  assert hi+1e-10>=lo
  b[z]=min(max(0.,lo),hi)
 for x,y,k in rows:
  gain=exp(a[k[0]]+b[key(k)])
  u=max(x[0],y[0]/gain)/exp(m)
  assert u<=x[1]*exp(m)+1e-9 and u*gain<=y[1]*exp(m)+1e-9
  fixed.append([*k,u,u*gain,gain])
 return dict(s=exp(m),limiting=w,rows={i:exp(y)for i,y in a.items()},cols={str(k):exp(t)for k,t in b.items()},fit=fixed)
def stack(tt=[100],**kw):
 return [v for i,t in product((1,2,3),tt)for v in pairs(i,t,**kw)]
