"""Retrospective, cross-history prediction. No imputed values in observed-data results."""
from geometry import read,root,clean,F,combinations
from itertools import permutations
from statistics import median
import json,sys
D={int(r['row']):(F(r['cd_percent']),F(r['activity_percent']))for r in read('table2b.csv') if r['activity_percent']!='ND'}
keys=('mean','median','identity','offset','median_offset','linear','isotonic')
def avg(x):return sum(x)/len(x)
def iso(d,q):
 blocks=[]
 for x,y in sorted(d):
  blocks.append(([x],y))
  while len(blocks)>1 and blocks[-2][1]/len(blocks[-2][0])>blocks[-1][1]/len(blocks[-1][0]):
   xl,yl=blocks.pop();xa,ya=blocks.pop();blocks.append((xa+xl,ya+yl))
 p=[(x,y/len(z))for z,y in blocks for x in z]
 if q<=p[0][0]:return p[0][1]
 if q>=p[-1][0]:return p[-1][1]
 return next(a+(b-a)*(q-l)/(r-l)for (l,a),(r,b)in zip(p,p[1:])if l<=q<=r)
def predict(d,q):
 x,y=zip(*d);z=[b-a for a,b in d]
 x0,y0=avg(x),avg(y)
 slope=sum((a-x0)*(b-y0)for a,b in d)/sum((a-x0)**2 for a in x)
 return dict(zip(keys,[y0,median(y),q,q+avg(z),q+median(z),y0+(q-x0)*slope,iso(d,q)]))
def score(d,k=1,full=False):
 a=[];forecasts={}
 for omitted in combinations(d,k):
  tr=[v for j,v in d.items()if j not in omitted]
  for i in omitted:
   x,y=d[i];q=predict(tr,x)
   if k==1:forecasts[i]=q
   a.append({m:abs(v-y)for m,v in q.items()})
 res={m:avg([r[m]for r in a])for m in keys}
 return dict(mae=res,by_row=forecasts) if full else res
def relabel(d):
 # For leave-one-out, offset residual equals n/(n-1)*(y-x-average(y-x)).
 x=[int(s*10)for s,t in d.values()];y=[int(t*10)for s,t in d.values()]
 n=len(y);c=sum(y)-sum(x)
 costs=[[abs(n*(b-a)-c) for b in y]for a in x]
 def loss(p):return sum(row[i] for row,i in zip(costs,p))
 z=loss(range(n));le=eq=N=0
 for p in permutations(range(n)):
  v=loss(p);le+=v<=z;eq+=v==z;N+=1
 return dict(n=N,as_good=le,tie=eq,observed=F(z,10*n*(n-1)))
def unknown(d,q):
 # Exact piecewise-linear mean difference using all knots of both absolute losses.
 a=[y for x,y in d.values()];z=[y-x for x,y in d.values()]
 N=len(d)+1
 knots={F(0),F(100)}
 for known,h in [(a,0),(z,q)]:
  knots|={N*v-sum(known)+h for v in known}|{avg(known)+h}
 def loss(vals):return sum(abs(N*y-sum(vals))for y in vals)/(N*(N-1))
 vals=sorted((u,loss(a+[u])-loss(z+[u-q])) for u in knots if 0<=u<=100)
 parts=[]
 for (l,a0),(r,b)in zip(vals,vals[1:]):
  m=(b-a0)/(r-l);c=b-m*r
  if parts and parts[-1][2:]==[m,c]:parts[-1][1]=r
  else:parts.append([l,r,m,c])
 roots=[-c/m for l,r,m,c in parts if m and l<=-c/m<=r]
 for l,r,m,c in parts:
  for u in (l,r,(l+r)/2):
   t=score({**d,2:(q,u)})
   assert t['mean']-t['offset']==m*u+c
 return dict(parts=parts,roots=roots,fixed_break=(avg(a)+avg(z)+q)/2)
def report():
 base=score(D,full=True)
 drops={i:score({j:v for j,v in D.items()if j!=i})for i in D}
 test=relabel(D)
 assert test['observed']==base['mae']['offset']
 q=F(next(r['cd_percent'] for r in read('table2b.csv') if r['activity_percent']=='ND'))
 val=predict(list(D.values()),q)
 assert len(D)==9 and q==F('93.4')
 return clean(dict(full=base,drop=drops,delete_two_per_fold=score(D,2),
   capped=score({i:(min(F(100),x),y)for i,(x,y)in D.items()}),
   wins={k:sum(r[k]>r['offset']for r in drops.values())for k in ['mean','median']},
   baseline=val,relabel=test,ND=unknown(D,q)))
if __name__=='__main__':
 z=report();p=root/'prediction.json'
 if '--save' in sys.argv:p.write_text(json.dumps(z,indent=1)+'\n',encoding='utf8')
 assert z==json.loads(p.read_text('utf8'))
 print('PASS held-out errors and missing-value breakpoints')
 for k in ['full','wins','delete_two_per_fold','capped','ND','relabel']:
  print(k,z[k]['mae'] if k=='full' else z[k])
 print('deleted row, improvement over mean and over median',[(i,round(r['mean']-r['offset'],3),round(r['median']-r['offset'],3))for i,r in z['drop'].items()])
