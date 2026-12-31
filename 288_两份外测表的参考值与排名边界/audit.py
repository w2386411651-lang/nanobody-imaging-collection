from collections import Counter,defaultdict
from decimal import Decimal as D,getcontext
from functools import cmp_to_key
from itertools import combinations
from pathlib import Path
from statistics import median
import csv,io,sys,json
if not __debug__:raise RuntimeError('Assertions required')
getcontext().prec=64
def read(s):
 with open(s+'.csv',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def save(s,h,rows):
 f=io.StringIO();w=csv.writer(f,lineterminator='\n');w.writerow(h.split());w.writerows(rows)
 p=Path(s+'.csv');v=f.getvalue().encode('utf-8-sig')
 if '--generate'in sys.argv:p.write_bytes(v)
 else:assert p.read_bytes()==v,s
def num(x):return f'{x:.9f}'
T=read('source/trace')
R={int(r['row118']):r for r in T if r['row118']}
J=sorted(R);key={j:R[j]['doi']for j in J}
I={k:sorted([i for i in J if R[i]['tier']in h])for k,h in [('core45',('core',)),('same51',('core','id')),('catalog59',('core','id','different','only118'))]}
assert [len(q)for q in I.values()]==[45,51,59]
deltas={int(r['row118']):{k:int(v)for k,v in r.items()}for r in read('source/changes')}
M=json.loads(Path('source/moments.json').read_bytes());S=M['scale'];F=M['full']
models=['NBsTem','NanoMelt','DeepSTABp','TEMPRO']
def score(v,H=F):
 n=H['n'];u,c=H['y']
 u+=sum(deltas[i]['sy']for i in v);c+=sum(deltas[i]['sy2']for i in v)
 out=[]
 for a in models:
  x,x2,xy,e,z=H[a]
  xy+=sum(deltas[i][a+'_xy']for i in v)
  e+=sum(deltas[i][a+'_ae']for i in v)
  z+=sum(deltas[i][a+'_se']for i in v)
  assert z==x2+c-2*xy
  out.append([(n*xy-x*u)/D((n*x2-x*x)*(n*c-u*u)).sqrt(),D(e)/(n*S),(D(z)/n).sqrt()/S])
 return out
def grouped(k):
 g=defaultdict(list)
 for j in I[k]:g[key[j]].append(j)
 return g
def thresholds():
 out=[]
 for col in ('delta83','delta118'):
  for tag,C in [('any',T),*[(k,[R[j]for j in v])for k,v in I.items()]]:
   z=[abs(D(r[col]))for r in C if r[col]!='']
   out.append([col,tag,len(z),*[sum(x<=D(t)for x in z)for t in ('0','1e-10','0.05','0.1','0.5','1')],str(median(z)),num(sum(z)/len(z))])
 save('distances','field scope n exact t1e10 t005 t01 t05 t1 median_abs mean_abs',out)
 print(out[:5])
def sign(a):return (a>0)-(a<0)
def make(k,opp,metric):
 a,b=models[0],opp
 u=F['n'];m=F['y'][0]
 def coef(a):
  x,x2,xy,e,z=F[a]
  if metric=='r':return u*xy-x*m,[u*deltas[i][a+'_xy']-x*deltas[i]['sy']for i in I[k]],u*x2-x*x
  h=('ae'if metric=='mae'else 'se')
  return -e if h=='ae'else -z,[-deltas[i][a+'_'+h]for i in I[k]],1
 x,X,p=coef(a);y,Y,q=coef(b)
 # sign(x/sqrt(p)-y/sqrt(q)) with integers including negative covariances
 def cmp(val):
  s,t=val
  return sign(sign(s)-sign(t))if sign(s)!=sign(t)else sign(s)*sign(s*s*q-t*t*p)
 d=dict(zip(I[k],zip(X,Y)))
 def combine(ix):return x+sum(d[i][0]for i in ix),y+sum(d[i][1]for i in ix)
 assert cmp((x,y))==1
 def diff(i,j):return cmp((d[i][0]-d[j][0],d[i][1]-d[j][1]))
 order=sorted(I[k],key=cmp_to_key(diff))
 def howfar():
  for n in range(1,len(order)+1):
   if cmp(combine(order[:n]))<0:return n,order[:n]
  return None,[]
 return lambda ii:cmp(combine(ii)),howfar()


def ids(v):return ' '.join(map(str,sorted(v)))
def results():
 scores=[]
 for k in ['baseline',*I,'rest']:
  H=M['rest']if k=='rest'else F
  for a,t in zip(models,score(I.get(k,[]),H)):
   scores.append([k,H['n'],a,*map(num,t)])
 save('scores','scope n model r mae rmse',scores)
 rows=[];bundles=[]
 for k in I:
  G=grouped(k);g=sorted(G)
  cases=[(b,sum([G[t]for t in b],[]))for i in range(len(g)+1)for b in combinations(g,i)]
  tests=[(a,m,*make(k,a,m))for a in models[1:]for m in ['r','mae','rmse']]
  for h,(b,v)in enumerate(cases):
   signs=[f(v)for a,m,f,r in tests]
   bundles.append([k,h,' '.join(b),len(v),*signs])
  for a,m,f,(n,rows0)in tests:
   rev=[(b,v)for b,v in cases if f(v)<0]
   tied=sum(f(v)==0 for b,v in cases)
   if n:assert f(rows0)<0
   if rev:
    b,v=min(rev,key=lambda z:(len(z[0]),len(z[1])))
    assert n and n<=len(v)
   else:b,v=[],[]
   rows.append([k,a,m,n or '',ids(rows0),len(G),len(cases),len(rev),tied,len(b)or '',len(v)or '',' '.join(b),min([len(t[1])for t in rev],default='')])
 save('switches','scope case switched_dois rows '+' '.join(a+'_'+m for a,m,f,r in tests),bundles)
 save('thresholds','scope opponent metric min_rows witness_rows sources cases reversed tied min_sources witness_size witness_sources fewest_rows_in_bundles',rows)
def necessary():
 out=[]
 for k in I:
  G=grouped(k)
  for m in ('r','mae','rmse'):
   q=[r for r in read('switches')if r['scope']==k and r['TEMPRO_'+m]=='-1']
   for h,v in sorted(G.items()):
    a=sum(h in r['switched_dois'].split() for r in q)
    out.append([k,m,h,len(v),len(q),a,len(q)-a,int(bool(q)and a==len(q))])
 save('necessary','scope metric doi group_size reversed with_change without_change necessary',out)

if __name__=='__main__':
 thresholds();results();necessary()
 print('Matched records, correlations, prediction errors, exact threshold witnesses and source bundles checked.')
