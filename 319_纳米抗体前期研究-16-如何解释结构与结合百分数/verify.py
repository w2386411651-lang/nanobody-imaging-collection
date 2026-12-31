"""Independent check using endpoint pairs and the interval-means formula for isotonic regression."""
import csv,json,itertools,statistics,math
from pathlib import Path
from fractions import Fraction as F
root=Path(__file__).resolve().parent
def read(file):
 with (root/file).open(encoding='utf8')as f:return list(csv.DictReader(f))
def close(a,b):assert abs(float(a)-float(b))<2e-9,(a,b)
def mix(z,X):
 ep=z['endpoints']
 for u in ep:
  close(sum(u[:4]),100)
  assert min(u)>=0
 res=[]
 for row,weights,p in zip(X,z['weights'],z['fitted'],strict=True):
  close(sum(weights),1)
  assert min(weights)>=0
  for k,m in enumerate(p):
   close(m,sum(u[k]*c for u,c in zip(ep,weights,strict=True)))
   res.append(abs(row[k]-m))
 assert max(res)<=z['error']+1e-10
def verify_dual(B,rows,D,lower,fuzzy):
 # The maximum of a linear form on a product of two simplexes
 # occurs on one of sixteen pairs of vertices.
 assert all(i in rows for i,j,t in D)
 norm=sum(abs(t)for i,j,t in D)
 ll=min(sum(t*(B[i][j]-(B[i][4]if j==a else 0)-(100-B[i][4] if j==b else 0))for i,j,t in D) for a,b in itertools.product(range(4),repeat=2))/norm
 close(ll,lower)
 x,y=rows[0],rows[-1]
 bias=0
 for i,j,t in D:
  bias+=abs(t)*.5*(abs(B[x][j]-B[y][j])+2*fuzzy)/(B[x][4]-B[y][4]-1)
 close(ll-bias/norm,fuzzy)
 assert fuzzy>2
q=json.loads((root/'geometry.json').read_text('utf8'))
for group in 'VG':
 G=q[group]
 X=[[int(r[k])for k in ('helix','sheet','turn','coil','activity')]for r in read('reported.csv')if r['group']==group]
 assert len(X)==6 and all(sum(r[:4])==100 for r in X)
 for key in ('line','plane','line_ordered','activity_weight','reference_fixed'):
  mix(G[key],X)
  if key in ('activity_weight','reference_fixed'):
   for r,w in zip(X,G[key]['weights']):close(w[0]*100,r[-1])
 for z in G['plane']['lower']:
  w=list(map(F,z['weights']));assert sum(w)==0
  assert [sum(w[i]*X[i][j]for i in range(6))for j in range(4)]==z['v']
  close(1/sum(map(abs,w)),z['bound'])
 close(min(t['bound']for t in G['plane']['lower']),G['plane']['error'])
 if group=='G':continue
 close(G['line']['error'],(21-math.sqrt(301))/2)
 for z in G['joint'].values():mix(z,X)
 for z in G['frontier']['cases']:
  e=z['allow_activity'];d=z['allow_composition']
  a,b=z['endpoints']
  for i,y in enumerate(z['fitted']):
   alpha=(y[4]-b[4])/(a[4]-b[4])
   close(alpha,z['weights'][i][0])
   assert abs(y[4]-X[i][4])<=e+1e-9
   for j in range(4):
    close(y[j],b[j]+alpha*(a[j]-b[j]))
    assert abs(y[j]-X[i][j])<=d+1e-9
  w=min((x5-x6)/(x2-x6)for x2,x5,x6 in itertools.product(*[[r[4]-e,r[4]+e]for r in (X[1],X[4],X[5])]))
  close((X[4][3]-w*X[1][3]-(1-w)*X[5][3])/2,d)
 B=dict(enumerate(X,1))
 D=[(i+1,j,t)for i,j,t in G['activity_weight']['dual_zero_based']]
 verify_dual(B,list(B),D,G['activity_weight']['error'],G['activity_rounding_lower'])
 for i,z in G['leave_one'].items():
  verify_dual(B,[r for r in B if r!=int(i)],z['dual_row1_col0'],z['activity_fixed_lower'],z['activity_rounding_lower'])
m=statistics.mean;med=statistics.median
def other(train,t):
 x,y=zip(*sorted(train))
 estimates=[max(min(m(y[a:b+1])for b in range(i,len(x)))for a in range(i+1))for i in range(len(x))]
 iso=estimates[0]
 for i,z in enumerate(x):
  if t>=z:iso=estimates[i]
  elif i>0 and x[i-1]<t:iso+=(t-x[i-1])/(z-x[i-1])*(estimates[i]-estimates[i-1])
 e=[a-b for a,b in zip(x,y)]
 f=statistics.linear_regression(x,y)
 return dict(mean=m(y),median=med(y),offset=t-m(e),median_offset=t-med(e),identity=t,
   linear=t*f.slope+f.intercept,isotonic=iso)
def cv(d,k,expected):
 a={j:[]for j in expected}
 for keys in itertools.combinations(d,k):
  tr=[v for i,v in d.items()if i not in keys]
  for i in keys:
   s,y=d[i]
   for label,v in other(tr,s).items():a[label].append(abs(v-y))
 for j,l in a.items():close(m(l),expected[j])
S=json.loads((root/'prediction.json').read_text('utf8'))
D={r['row']:(float(r['cd_percent']),float(r['activity_percent']))for r in read('table2b.csv')if r['activity_percent']!='ND'}
cv(D,1,S['full']['mae']);cv(D,2,S['delete_two_per_fold'])
for j in D:cv({i:r for i,r in D.items()if i!=j},1,S['drop'][j])
def gap(u):
 A=[v[1]for v in D.values()]+[u]
 R=[b-a for a,b in D.values()]+[u-93.4]
 def loo(X):return m(abs(v-m(X[:i]+X[i+1:]))for i,v in enumerate(X))
 return loo(A)-loo(R)
for u in [i/4 for i in range(401)]+[41.9]:
 for a,b,s,t in S['ND']['parts']:
  if a<=u<=b:close(gap(u),s*u+t)
close(gap(41.9),0)
print('PASS geometry, 7 dual bounds, 7 prediction rules, deletions and piecewise losses')
