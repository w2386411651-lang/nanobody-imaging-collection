"""Population-SD sensitivity. Run with Python 3.11+ from any directory (stdlib).
Reads source/published.csv, writes population.csv and JSON to standard output.
mu = mean and s = population SD. All sorted triples with these moments are
mu + s*(-t-z, 2t, -t+z)/(2*sqrt(2)), z=sqrt(3*(4-t*t)), -1<=t<=1.
This follows by solving for min/max at fixed median mu+s*t/sqrt(2);
ordering gives precisely this t range. Both outer coordinates decrease and
the median increases, so endpoint enclosures contain every point on a bin.
The coefficient norm is bounded coordinatewise by sqrt(2). Varying both
mu and s independently by eps changes a value by <=(1+sqrt(2))*eps<3*eps.
All upper bounds on failed edges use enlarged boxes, so they hold uniformly.
The explicit assignments are verified by direct comparisons over those same
perturbations and imply attainability for each choice of the perturbed inputs.
"""
import math,csv,json
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
S=10**24
EPS=F(1,10**6)
PAD=math.ceil(EPS*3*S)
WITNESS={
 ('DC',False):[0,17,41,0,0,40,12,0,34,27,0,0,40,15,43,0,13,0,24,24],
 ('DC',True):[0,17,41,0,0,40,12,0,34,0,34,0,40,15,43,0,13,0,24,24],
 ('DE',True):[15,15,0,0,0,24,44,0,31,41,15,0,0,24,24,24,24,24,24,24]}
WITNESS['DE',False]=WITNESS['DE',True]
MAXIMAL=[24]*9+[0]+[24]*10
def bounds(x):
 m=math.isqrt(x.numerator*S*S//x.denominator)
 return m,m+1
def point(p,t):
 assert -1<=t<=1
 m,s=p
 a,b=bounds(t*t*s*s/2)
 if t<0:a,b=-b,-a
 l,h=bounds((4-t*t)*s*s*3/2)
 u=math.floor(m*S)
 return (u+(-b-h)//2,u+a,u+(l-b)//2),(u+1+(-a-l+1)//2,u+1+b,u+1+(h-a+1)//2)
def box(x,y):
 return (tuple(min(a,b)-PAD for a,b in zip(x[0],y[0])),
         tuple(max(a,b)+PAD for a,b in zip(x[1],y[1])))
def relations(g,n,positive,edges):
 # A comparison can fail only if its nine strict wins are not certified.
 # For efficiency, two wins at matching sorted ranks certify >=5 of nine:
 # ranks 1+2 cover 3+2 wins, 2+3 cover 4+1, 1+3 cover 3+2.
 tables=[]
 for q in g:
  p=[point(q,F(2*i-n,n)) for i in range(n+1)]
  cells=[box(x,y) for x,y in zip(p,p[1:])]
  tables.append([None if positive and r[1][0]<0 else r for r in cells])
 rel={}
 for a,b in edges:
  rows=[]
  for row in tables[a]:
   z=0
   if row:
    u,v,w=row[0]
    for k,other in enumerate(tables[b]):
     if other:
      x,y,t=other[1]
      if (u>x)+(v>y)+(w>t)<2:z|=1<<k
   rows.append(z)
  if any(rows):rel[a,b]=rows
 return rel
def indices(x):
 while x:
  t=x&-x
  yield t.bit_length()-1
  x-=t
def transpose(rows):
 r=[0]*len(rows)
 for i,z in enumerate(rows):
  for k in indices(z):r[k]|=1<<i
 return r
def upper(rel):
 # Max number of edges that survive necessary conditions. Selecting an edge
 # propagates the remaining bin domains at both ends until stable. An empty
 # domain rules out a subset; non-empty ones may still be infeasible. Each
 # branch either selects or omits one edge. Hence the count is an upper bound.
 r={**rel,**{(b,a):transpose(rows)for (a,b),rows in rel.items()}}
 N=len(next(iter(r.values())))
 best=0
 @lru_cache(None)
 def allowed(a,b,dom):
  z=0
  for k in indices(dom):z|=r[a,b][k]
  return z
 def ac(dom,used):
  update=True
  while update:
   update=False
   for a,b in used:
    for i,j in ((a,b),(b,a)):
     new=dom[j]&allowed(i,j,dom[i])
     if not new:return False
     if new!=dom[j]:
      dom[j]=new;update=True
  return True
 def search(d,used,left):
  nonlocal best
  if len(used)+len(left)<=best:return
  opts=[]
  for a,b in left:
   da=allowed(a,b,d[a])&d[b]
   if da:
    db=allowed(b,a,d[b])&d[a]
    opts.append((da.bit_count()*db.bit_count(),(a,b)))
  if len(used)+len(opts)<=best:return
  if not opts:
   best=len(used)
   return
  opts.sort(reverse=True)
  o=opts[-1][1];rest=[v for _,v in opts[:-1]]
  g=d[:]
  if ac(g,used+[o]):search(g,used+[o],rest)
  search(d,used,rest)
 search([(1<<N)-1]*20,[],list(rel))
 return best
def verify(g,pos,require_positive):
 values=[]
 for row,j in zip(g,pos,strict=True):
  pt=point(row,F(j-24,24))
  values.append(box(pt,pt))
 minimum=min(x[0][0]for x in values)
 if require_positive:assert minimum>0
 wins=[];lost=[]
 for a in range(20):
  for b in range(a):
   if sum(x>y for x in values[a][0]for y in values[b][1])>=5:wins.append((a,b))
   if sum(x<y for x in values[a][1]for y in values[b][0])>=5:lost.append((a,b))
 assert len(wins)+len(lost)==190
 def counts(edges):return [len(edges),sum(a==b+1 for a,b in edges)]
 return counts(wins),counts(lost),minimum//(S//10**8)
def main():
 if not __debug__:raise RuntimeError('Use normal mode to retain assertions')
 with (Path(__file__).resolve().parent/'source'/'published.csv').open(encoding='utf-8-sig')as fp:
  rows=list(csv.DictReader(fp))
 report=[]
 for p in ('DC','DE'):
  g=sorted((F(t['mean']),F(t['sd']))for t in rows if t['id'].startswith(p+'_'))
  assert len(g)==20 and min(s for _,s in g)>EPS
  assert min(a[0]-b[0]for a,b in zip(g[1:],g))>2*EPS
  maxwins,_,_=verify(g,MAXIMAL,True)
  assert maxwins==[190,19]
  for nonneg in (False,True):
   edges=[(a,b)for a in range(20)for b in range(a)]
   outer=relations(g,32,nonneg,edges)
   outer=relations(g,128,nonneg,outer)
   adjacent={k:v for k,v in outer.items()if k[0]==k[1]+1}
   # Each still-undecided edge may be reversed separately at a grid point.
   candidates=[]
   for q in g:
    v=[point(q,F(j-80,80)) for j in range(161)]
    candidates.append([a for a in v if not nonneg or a[0][0]>PAD])
   for i,j in outer:
    assert any(sum(a+2*PAD<b for a in x[1]for b in y[0])>=5
               for x in candidates[i]for y in candidates[j])
   cap=[upper(outer),upper(adjacent)]
   wins,losses,minval=verify(g,WITNESS[p,nonneg],nonneg)
   assert losses==cap
   report.append(dict(panel=p,nonnegative=nonneg,upper_failed=cap,individual=[190-len(outer),19-len(adjacent)],
     achieved_failed=losses,minimum_wins=wins,maximum_wins=maxwins,
     minimum_witness_value_lower_times_1e8=minval))
 with (Path(__file__).resolve().parent/'population.csv').open('w',encoding='utf8',newline='')as fp:
  w=csv.writer(fp,lineterminator='\n')
  w.writerow('panel nonnegative indiv_all indiv_adj min_all min_adj max_all max_adj max_fail_all max_fail_adj min_witness_times_1e8'.split())
  for r in report:
   w.writerow([r['panel'],int(r['nonnegative']),*r['individual'],*r['minimum_wins'],*r['maximum_wins'],*r['upper_failed'],r['minimum_witness_value_lower_times_1e8']])
 print(json.dumps(dict(absolute_eps=str(EPS),order=['all','adjacent'],results=report),indent=2))
if __name__=='__main__':main()
