"""Recompute from the rest panel and per-row changes, never calling the primary algorithms."""
from decimal import Decimal as D,getcontext
import csv,hashlib,json,itertools,statistics
from pathlib import Path
from collections import Counter
if not __debug__:raise RuntimeError('Enable assertions')
getcontext().prec=72
def get(s):
 with open(s+'.csv',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
if Path('SHA256SUMS.txt').exists():
 for r in Path('SHA256SUMS.txt').read_text(encoding='utf-8-sig').splitlines():
  h,k=r.split('  ',1)
  assert hashlib.sha256(Path(k).read_bytes()).hexdigest()==h,k
def near(a,b):assert abs(D(a)-D(b))<=D('5.001e-10'),(a,b)
def ids(s):return set(map(int,s.split()))
M=json.loads(Path('source/moments.json').read_bytes())
h=M['rest'];S=D(M['scale']);n=D(118)
cols=['NBsTem','NanoMelt','DeepSTABp','TEMPRO'];A,B,L,C=cols
ref=get('source/trace')
E={int(t['row118']):t for t in ref if t['row118']}
z={int(t['row118'])for t in get('source/matches')if int(t['exact'])}
prior={int(t['row118']):int(t['row83'])for t in get('source/prior')}
ext={int(t['row']):t['source'] for t in get('source/external')}
T=set(E);I={i for i in T if E[i]['row83']};K={i for i in I if int(E[i]['row83'])==prior.get(i)}
U={'core45':K,'same51':I,'catalog59':T}
assert len(T)==len(z)==59 and z-T=={114}and T-z=={9}
assert len(I)==51 and len(K)==45 and set(prior)-K=={13} and prior[13]==1
assert ext[1]=='10.1002/prot.24671' and E[13]['doi']=='10.1093/protein/gzu001'
assert all(ext[int(t['row83'])].casefold()==t['doi']for t in ref if t['row83'])
assert len({t['row83']for t in ref if t['row83']})==57
assert sum(bool(t['raw_row'])for t in E.values())==37 and all(t['delta_raw']=='0'for t in E.values()if t['raw_row'])
assert Counter(t['compatible'] for t in get('source/original') if t['row118'])=={'CD':8,'either':1}
for r in get('distances'):
 v=[abs(D(t[r['field']]))for t in (ref if r['scope']=='any'else [E[i]for i in U[r['scope']]])if t[r['field']]]
 near(statistics.median(v),r['median_abs']);near(statistics.mean(v),r['mean_abs'])
 assert len(v)==int(r['n'])
 for m,k in zip(['0','1e-10','0.05','0.1','0.5','1'],'exact t1e10 t005 t01 t05 t1'.split()):
  assert sum(u<=D(m)for u in v)==int(r[k])
raw={};alt={};x={p:{}for p in cols}
for t in get('source/changes'):
 i=int(t['row118']);s=D(t['sy']);raw[i]=(D(t['sy2'])/s-s)/2;alt[i]=raw[i]+s
 assert raw[i]-alt[i]==D(E[i]['delta118'])*S
 for p in cols:
  q=x[p][i]=D(t[p+'_xy'])/s
  assert abs(q-alt[i])-abs(q-raw[i])==D(t[p+'_ae'])
  assert (q-alt[i])**2-(q-raw[i])**2==D(t[p+'_se'])
 assert (raw[i]==x[A][i])==(i in z)
assert set(raw)==T
sx={p:h[p][0]+sum(x[p].values())for p in cols}
dx={p:(h[p][1]+sum(y*y for y in x[p].values())-sx[p]**2/n).sqrt() for p in cols}
def scores(y):
 r={};m=D(h['n']+len(y));sy=h['y'][0]+sum(y.values())
 v=h['y'][1]+sum(a*a for a in y.values())-sy*sy/m
 for p in cols:
  a,b,c,e,f=h[p]
  w=a+sum(x[p][i]for i in y)
  d=b+sum(x[p][i]**2 for i in y)-w*w/m
  cc=c+sum(x[p][i]*t for i,t in y.items())-w*sy/m
  ee=e+sum(abs(x[p][i]-t)for i,t in y.items())
  ff=f+sum((x[p][i]-t)**2 for i,t in y.items())
  r[p]=dict(r=cc/(d*v).sqrt(),mae=ee/m/S,mse=ff/m/S**2,rmse=(ff/m).sqrt()/S)
 return r
def scenario(V):return {i:alt[i]if i in V else raw[i] for i in T}
def gap(y,m,p=B):
 r=scores(y)
 return (1 if m=='r'else -1)*(r[A][m]-r[p][m])
for r in get('scores'):
 s=r['scope'];g=scores({}if s=='rest'else scenario(U.get(s,[])))[r['model']]
 for m in ['r','mae','rmse']:near(g[m],r[m])
for r in get('leave_one'):
 g=scores(scenario([i for i in U[r['scope']]if E[i]['doi']!=r['held_at_original']]))
 for p in cols:near(g[p]['r'],r[p])
print('Provenance, distances, three sets, scores and all source omissions verified.')
def sg(x):return (x>0)-(x<0)
def d(i,p):return (x[A][i]-sx[A]/n)/dx[A]-(x[p][i]-sx[p]/n)/dx[p]
def contrib(i,p,m):
 if m=='r':return d(i,p)*(alt[i]-raw[i])
 k=1 if m=='mae'else 2
 def row(u):return abs(u-x[p][i])**k-abs(u-x[A][i])**k
 return row(alt[i])-row(raw[i])
switches=get('switches')
for k,v in U.items():
 src=set(E[i]['doi']for i in v);seen=set();rev=Counter()
 W=[r for r in switches if r['scope']==k]
 for row in W:
  group=frozenset(row['switched_dois'].split());assert group<=src and group not in seen
  seen.add(group)
  t={i for i in v if E[i]['doi']in group};assert len(t)==int(row['rows'])
  r=scores(scenario(t))
  for p,m in itertools.product(cols[1:],['r','mae','rmse']):
   f=int(row[p+'_'+m])
   assert f==sg(r[A][m]-r[p][m])*(1 if m=='r'else -1)
 assert len(seen)==2**len(src)
 for r in get('thresholds'):
  if r['scope']!=k:continue
  p,m=r['opponent'],r['metric']
  change=[s for s in W if int(s[p+'_'+m])<0]
  assert len(change)==int(r['reversed']) and int(r['tied'])==sum(int(s[p+'_'+m])==0 for s in W)
  assert min((len(s['switched_dois'].split())for s in change),default=0)==int(r['min_sources']or 0)
  assert min((int(s['rows'])for s in change),default=0)==int(r['fewest_rows_in_bundles']or 0)
  order=sorted(v,key=lambda i:contrib(i,p,m))
  t=next((i for i in range(len(v)+1)if gap(scenario(order[:i]),m,p)<0),0)
  assert t==int(r['min_rows']or 0)
  if t:
   ix=ids(r['witness_rows'])
   assert len(ix)==t and ix<=v and gap(scenario(ix),m,p)<0
  else:assert gap(scenario([i for i in order if contrib(i,p,m)<0]),m,p)>0
print('All 2432 source scenarios and 27 independent threshold checks passed.')
for row in get('bounds'):
 v=U[row['scope']];m=row['metric'];t=ids(row['witness'])
 y=scenario(t);r=scores(y);g=gap(y,m)
 assert t<=v and len(t)==int(row['count'])and g>0
 near(g,row['minimum'])
 for p in (A,B):near(r[p][m],row[p])
 mu=(h['y'][0]+sum(y.values()))/n
 norm=(h['y'][1]+sum(a*a for a in y.values())-n*mu**2).sqrt()
 for i in v:
  u=raw[i]if i in t else alt[i]
  if m=='r':
   val=d(i,B)*(u-y[i])-g*((u-mu)**2-(y[i]-mu)**2)/(2*norm)
  elif m=='rmse':
   def sec(p):return ((u-x[p][i])**2-(y[i]-x[p][i])**2)/r[p][m]
   val=sec(B)-sec(A)
  else:val=contrib(i,B,m)*(-1 if i in t else 1)
  assert val>=0
for row in get('radius'):
 v=U[row['scope']];m=row['metric']
 for key in ['lo_units','hi_units','positive_at','negative_at']:
  rad=D(row[key])*(1 if key.endswith('units')else S)
  y=raw.copy()
  for i in v:
   if m=='r':f=lambda u:d(i,B)*u
   elif m=='mae':f=lambda u:abs(u-x[B][i])-abs(u-x[A][i])
   else:f=lambda u:(u-x[B][i])**2-(u-x[A][i])**2
   y[i]=min([min(raw[i],alt[i])-rad,max(raw[i],alt[i])+rad],key=f)
  assert sg(gap(y,m))==(1 if key in ('lo_units','positive_at')else -1)
print('Twelve bounds and signs on both sides of nine breakpoints verified at precision 72.')

for item in get('necessary'):
 k=item['scope'];src=item['doi'];field='TEMPRO_'+item['metric']
 W=[r for r in switches if r['scope']==k and r[field]=='-1']
 c=sum(src not in r['switched_dois'].split()for r in W)
 assert (len(W),c,len(W)-c,int(len(W)>0 and c==0))==tuple(int(item[t])for t in ('reversed','without_change','with_change','necessary'))
print('Source conditions verified against all archived scenarios.')
for row in get('joint'):
 k=row['scope'];v=U[k];rad=D(row['extra'])*S;above=ids(row['upper_rows'])
 assert above=={i for i in v if d(i,B)<0}=={i for i in v if x[A][i]<x[B][i]}
 y=raw.copy()
 for i in v:y[i]=max(alt[i],raw[i])+rad if i in above else min(alt[i],raw[i])-rad
 for m in ('r','mae','rmse'):
  f=gap(y,m)
  assert sg(f)==int(row[m+'_sign'])and abs(D(row[m+'_gap'])-f)<D('5.01e-21')
  if row['case']=='hi':assert f<0
  if row['case']=='lo'and m=='r':assert f>0
print('Recomputed 12 joint scenarios from the original rest group, confirming all gap signs.')
