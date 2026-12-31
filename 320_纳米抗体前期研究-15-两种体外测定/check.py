"""Cross-check with exhaustive common order enumeration and direct endpoint arithmetic."""
from pathlib import Path
from itertools import permutations,combinations
import csv,json,math
base=Path(__file__).resolve().parent
def read(s):
 with (base/(s+'.csv')).open(encoding='utf8')as f:return list(csv.DictReader(f))
data=json.loads((base/'results.json').read_text('utf8'))
def close(a,b):assert abs(a-b)<1e-11,(a,b)
def box(t):
 lo=[];hi=[]
 for x in t.split('|'):
  d=0.5*10**(-len(x.split('.')[1]))
  lo.append(float(x)-d);hi.append(float(x)+d)
 return min(lo),max(hi)
panels={}
for r in read('panels'):
 k=r['table']+'.'+r['block']+'.'+r['time']
 panels.setdefault(k,{})[int(r['row'])]=(box(r['H']),box(r['R']))
def best(d):
 # For a proposed common permutation, running maxima of the two
 # unscaled lower endpoints are optimal. Minimize the cost over all orders.
 vals=[]
 for p in permutations(d):
  a=b=0;m=1
  for i in p:
   (l,u),(v,w)=d[i]
   a=max(a,l);b=max(b,v)
   m=max(m,a/u,b/w)
  vals.append(m)
 return math.sqrt(min(vals))-1
def verify(d,s):
 close(best(d),s['extra'])
 for j,v in zip(d,s['leave_row']):close(best({i:d[i]for i in d if i!=j}),v)
 n=0
 for i,j in combinations(d,2):
  a,b=d[i];c,e=d[j]
  n+=a[1]<c[0]and b[0]>e[1] or c[1]<a[0]and e[0]>b[1]
 assert n==s['count']
for k,d in panels.items():verify(d,data['same_time']['hull']['by_stratum'][k])
assert sum(v['count'] for v in data['same_time']['hull']['by_stratum'].values())==74
f={}
for r in read('bars'):
 y=[int(r['mark'+str(j)]) for j in range(1,5)]
 x=[(int(r['zero'])-q+t)/(100*float(r['px_per_unit']))for q in y for t in (-25,25)]
 f[r['block'],r['row'],r['end']]=min(x),max(x)
assert len(read('reread'))==48
for r in read('reread'):
 l,h=f[r['block'],r['row'],r['end']]
 a,b,c=[int(r[k])for k in ['zero','hundred','edge']]
 assert l<=(a-c)/(a-b)<=h
s=data['contrast']
for g in 'AB':
 a=[];b=[]
 for i in range(1,7):
  x,y=panels['5.'+g+'.0'][i]
  v,w=panels['5.'+g+'.8'][i]
  z=[u*m/n/o for u in v for m in y for n in x for o in w]
  a.append((min(z),max(z)))
  j=str(i)
  H,R=f[g,j,'H'],f[g,j,'R']
  z=[u/m for u in H for m in R]
  b.append((min(z),max(z)))
  for k in (0,1):
   close(a[-1][k],s['main'][g]['Q']['table'][j][k])
   close(b[-1][k],s['main'][g]['Q']['chart'][j][k])
  q=s['examples'][g][j]
  assert H[0]<=q['H_chart']<=H[1] and R[0]<=q['R_chart']<=R[1]
  assert a[-1][0]<=q['Q_table']<=a[-1][1]
  close(q['H_chart']/q['R_chart'],q['Q_chart'])
  close(q['Q_chart'],.60+.08*q['Q_table'] if g=='A' else q['Q_table']/1.52)
 def gap(p):return max(v[0]/w[1] for v,w in zip(a,p))/min(v[1]/w[0]for v,w in zip(a,p))
 z=[gap(p)for p in permutations(b)]
 assert sum(t<=1 for t in z)==s['main'][g]['mapping']['feasible']==(0 if g=='A' else 696)
 close(max(1,gap(b)**(1/12))-1,s['main'][g]['extra_common'])
assert data['repeat']['width_mismatch'][0][0:2]==[8,'R']
assert len(data['repeat']['width_mismatch'])==1
assert data['control']['EP']['common'] is None
lo,hi=data['control']['base']['common']
assert lo<.972<hi<1
print('PASS 22 strata, 118 deletions, 48 chart readings, 1440 matchings, 12 constructive examples')
