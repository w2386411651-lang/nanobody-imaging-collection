"""Independent check of every orientation. Uses a looser bound with NO Taylor terms,
direct one-bit/two-bit perturbations of ranks and recursive optimization by persistency.
Only Python standard library. No scoring or optimizer module is imported."""
from pathlib import Path
import gzip,json,csv,hashlib,itertools,sys
from decimal import Decimal as D,getcontext
from collections import Counter
getcontext().prec=65
if not __debug__:raise RuntimeError('Assertions required')
path=Path('source/numbers.json.gz')
assert hashlib.sha256(path.read_bytes()).hexdigest()=='e58f51bcadfa46733c1c5c7db07cfc12afc076317cd945494880bf872719ed1c'
db=json.loads(gzip.decompress(path.read_bytes()),parse_float=D)
names=db['names'][:56];J=db['ix']
def ranks(y):
 order=sorted(range(len(y)),key=y.__getitem__)
 out=[0]*len(y);i=0
 while i<len(y):
  j=i+1
  while j<len(y) and y[order[i]]==y[order[j]]:j+=1
  for h in order[i:j]:out[h]=i+j-len(y)
  i=j
 return out
def ss(y):return sum(x*x for x in y)
def table(K):
 # No normalization linearization. Use old label norm and bound the discrepancy
 # by Cauchy-Schwarz. Compute all pair interactions as finite differences.
 A=[Counter()for _ in names];L=[Counter()for _ in names];err=D(0)
 for r in range(3):
  for fold in range(3):
   ix=[j for j,n in enumerate(db['F'][r])if n==fold]
   q=[db['Y'][j]for j in ix]
   slots={i:ix.index(j)for i,j in enumerate(J[:K])if j in ix}
   options=[t for k,j in slots.items()for t in [q[j],db['T'][k]]]
   assert max(Counter(options).values())<=2
   R=ranks(q);S=ss(R)
   coeff={():R};dc={}
   for n in (1,2):
    for b in itertools.combinations(slots,n):
     a=q.copy()
     for i in b:a[slots[i]]=db['T'][i]
     z=ranks(a);v=ss(z)-S
     w=[x-y for x,y in zip(z,R)]
     if n==2:
      i,j=b;v-=dc[i,]+dc[j,]
      w=[x-y-t for x,y,t in zip(w,coeff[i,],coeff[j,])]
     dc[b]=v
     if n==1 or any(w):coeff[b]=w
   epsilon=D(sum(map(abs,dc.values())))/S
   assert epsilon<=D('.01')
   err+=D(2)*epsilon/D('1.99')/9
   sparse={b:[(i,u)for i,u in enumerate(w)if u]for b,w in coeff.items()}
   for j in range(len(names)):
    x=[db['P'][j][r][i]for i in ix];w=ranks(x)
    d=D(S*ss(w)).sqrt()*9
    for b,terms in sparse.items():
     A[j][b]+=int(sum(w[i]*t for i,t in terms)*D(10**14)/d)
    # LCM-weighted exact sums for MAE.
    wt=213*214//len(ix)
    L[j][()]+=sum(abs(a-b)for a,b in zip(x,q))*wt
    for i,t in slots.items():
     L[j][i,]+=(abs(x[t]-db['T'][i])-abs(x[t]-q[t]))*wt
 # Fewer than 9*2*(1+53+1378) truncated terms, each <1e-14
 return A,L,err+D('0.0000000003')
def minq(base,u,edges):
 # At each branch decide any variable with one-signed conditional effect.
 while u:
  pos=Counter();neg=Counter();deg=Counter()
  for (i,j),val in edges.items():
   t=pos if val>0 else neg
   t[i]+=val;t[j]+=val;deg[i]+=1;deg[j]+=1
  key=next((i for i in u if u[i]+neg[i]>=0 or u[i]+pos[i]<=0),None)
  if key is None:
   key=max(u,key=deg.__getitem__);bit=None
  else:bit=int(u[key]+neg[key]<0)
  q=u.pop(key);rest={}
  for k in list(edges):
   if key in k:rest[sum(k)-key]=edges.pop(k)
  if bit==None:
   z=minq(base,u.copy(),edges.copy())
   for j,c in rest.items():u[j]+=c
   return min(z,minq(base+q,u,edges))
  if bit:
   base+=q
   for j,c in rest.items():u[j]+=c
 return base
def check(K):
 A,L,err=table(K);stats=Counter();seen=set();gap=D(2);clear=D(2)
 for row in csv.DictReader(open('source/limits'+str(K)+'.csv',encoding='utf-8-sig')):
  metric=row['metric'];i=int(row['i']);j=int(row['j'])
  assert names[i]==row['A'] and names[j]==row['B']and int(row['K'])==K
  assert (metric,i,j)not in seen
  seen.add((metric,i,j))
  if metric=='rho':
   t={k:A[i][k]-A[j][k]for k in A[i].keys()|A[j].keys()}
   def opt(g):
    u={k:g*t[k,]for k in range(K)}
    edges={k:g*v for k,v in t.items()if len(k)==2 and v}
    return D(g*minq(g*t[()],u,edges))/10**14
   a=opt(1);b=opt(-1);e=err
  else:
   t={k:L[i][k]-L[j][k]for k in L[i]}
   s=D(9*213*214)
   a=(t[()]+sum(min(v,0)for k,v in t.items()if k))/s
   b=(t[()]+sum(max(v,0)for k,v in t.items()if k))/s
   e=D('1e-50')
  scale=D(row['scale']);u=D(row['error'])/scale
  low=D(row['approx_min'])/scale;high=D(row['approx_max'])/scale
  assert abs(a-low)<=e+u and abs(b-high)<=e+u
  for col,z in [('mask_min',low),('mask_max',high)]:
   mask=int(row[col]);assert 0<=mask<(1<<K)
   w=sum(v for k,v in t.items()if all(mask>>j&1 for j in k))
   w=D(w)/(10**14 if metric=='rho'else s)
   assert abs(w-z)<=e+u
  status='fixed'if a>e or b< -e else 'both' if a< -e and b>e else 'open'
  assert status==row['status']and status!='open'
  if metric=='rho':
   clear=min(clear,min(abs(a),abs(b))-e)
   if names[i]=='SVR/esm1b':gap=min(gap,a-e)
   if names[j]=='SVR/esm1b':gap=min(gap,-b-e)
  stats[metric,status]+=1
 assert seen=={(m,i,j)for m in ['rho','mae']for i,j in itertools.combinations(range(56),2)}
 assert gap>0
 print(K,'classified',stats,'rho error',float(err),'minimum clearance',float(clear),'certified top gap',float(gap),flush=True)
if __name__=='__main__':
 for k in [47,53]:check(k)

