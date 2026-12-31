"""Short certificate. Top five for two metrics. No search or saved result needed."""
from math import isqrt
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
    d=S*ss(w)*81;assert d>0
    for b,terms in sparse.items():
     u=sum(w[i]*t for i,t in terms)*10**14
     A[j][b]+=(1 if u>=0 else -1)*isqrt(u*u//d)
    # LCM-weighted exact sums for MAE.
    wt=213*214//len(ix)
    L[j][()]+=sum(abs(a-b)for a,b in zip(x,q))*wt
    for i,t in slots.items():
     L[j][i,]+=(abs(x[t]-db['T'][i])-abs(x[t]-q[t]))*wt
 # Fewer than 9*2*(1+53+1378) truncated terms, each <1e-14
 return A,L,err+D('0.00000000031')

def check(K):
 idx=dict(zip(J[:K],db['T'][:K]))
 high=D(0)
 for r in range(3):
  for f in range(3):
   ix=[i for i,t in enumerate(db['F'][r])if t==f];assert len(ix)in [213,214]
   for p in db['P'][:56]:
    high=max(high,sum(max(abs(p[r][i]-db['Y'][i]),abs(p[r][i]-idx.get(i,db['Y'][i])))for i in ix)/len(ix))
 assert high<D('9.99')
 print('K =',K,'max fold MAE below',high+D('1e-30'))
 A,L,e=table(K)
 same=[]
 for V in [A,L]:
  rho=V is A
  h=1 if rho else -1;sc=D(10**14 if rho else 9*213*214)
  R=sorted(range(56),key=lambda i:-h*V[i][()])
  same.append(set(R[:5]))
  gaps=[]
  for i,j in itertools.product(R[:5],R[5:]):
   t={k:h*(V[i][k]-V[j][k])for k in V[i].keys()|V[j].keys()}
   # Relax every nonconstant monomial independently to [0,1].
   lower=(t[()]+sum(min(v,0)for k,v in t.items()if k))/sc
   lower-=(e if rho else 0)+D('1e-30')
   gaps.append((lower,i,j))
  assert len(gaps)==255
  safety=D('.002')if rho else D('.02')
  assert min(gaps)[0]>safety
  print('rho' if rho else 'MAE', 'simple lower bound',min(gaps)[0], 'after rounding',min(gaps)[0]-safety)
 assert same[0]==same[1]
 print('Shared members',sorted(names[i]for i in same[0]))
if __name__=='__main__':
 for K in (47,53):check(K)
