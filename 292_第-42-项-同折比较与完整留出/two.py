"""Construct two complete extra rounds at the additive lower bound."""
from common import *
from local_two import cuts
import twin27
from one import parts
R=range(2);perm=list(itertools.permutations(D))
special={27,28,31,32,33,34,35,36}
def change(w):
 ks={G[i]for i in w}
 return tuple(sum(w[i][t]==a for i in w)-sum(caps[k][a] for k in ks)for t in R for a in D)
def vary(k):
 for w in cuts(k)[1].values():
  for p,q,h in product(perm,perm,R):
   yield {i:(p[x[h]],q[x[1-h]])for i,x in w.items()}
def tiny(ks,d):
 v=sum([idx[k]for k in ks],[])
 edges=[(i,j)for i,j in miss if i in v and j in v]
 def fee(z):
  return sum(max(0,sum(c==a and G[i]==k for i,c in zip(v,z))-caps[k][a])for k in ks for a in D)
 c=list(product(D,repeat=len(v)))
 for x in c:
  if fee(x)!=d:continue
  for y in c:
   if fee(y)!=0:continue
   w=dict(zip(v,zip(x,y)))
   if all(share(w[i],w[j])for i,j in edges):
    yield w
    yield dict(zip(v,zip(y,x)))
def pools():
 return [list(twin27.solutions()),list(vary(28)),list(vary(33)),list(tiny([31],1)),list(tiny([34,35],2)),list(tiny([36],1)),list(tiny([32],2))]
def choose(bank,rng,target):
 zero=(0,)*6
 L={zero:[]}
 for b in bank:
  B=b[:];rng.shuffle(B)
  bins=defaultdict(list)
  for w in B:bins[change(w)].append(w)
  A=list(L.items());rng.shuffle(A);L={}
  for e,M in A:
   for h,Y in bins.items():
    f=tuple(a+b for a,b in zip(e,h))
    if f in L:continue
    for w in Y:
     if 566 in w and not share(w[566],M[2][568]):continue
     L[f]=M+[w];break
 assert target in L
 W={i:v for w in L[target]for i,v in w.items()}
 assert all(share(W[i],W[j])for i,j in miss if i in W and j in W)
 return W
codes=list(product(D,repeat=2))
SUP={x:{y for y in codes if share(x,y)}for x in codes}
adj=graph(miss)
def place(V,w,n,rng,limit=2000):
 # Search one component and commit. Restart if subsequent components cannot fit.
 budget=[limit]
 def go(rem):
  if not rem:return True
  budget[0]-=1
  if budget[0]<0:return False
  choices={}
  for i in rem:
   K=G[i];v={c for c in codes if all(n[K,t,a]>0 for t,a in enumerate(c))}
   for j in adj[i]:
    if j in w:v.intersection_update(SUP[w[j]])
   if not v:return False
   choices[i]=v
  i=min(rem,key=lambda i:(len(choices[i]),-len(adj[i]),rng.random()))
  K=G[i]
  def score(c):return sum(n[K,t,a]/max(1,caps[K][a])for t,a in enumerate(c))+rng.random()*.65
  for c in sorted(sorted(choices[i]),key=score,reverse=True):
   w[i]=c
   for t,a in enumerate(c):n[K,t,a]-=1
   if go(rem-{i}):return True
   for t,a in enumerate(c):n[K,t,a]+=1
   del w[i]
  return False
 return go(set(V)-set(w))
def orth(v,w,n,rng):
 opts=list(product(itertools.permutations(D,2),perm,perm))
 rng.shuffle(opts)
 best=None
 for (a,b),p,q in opts:
  X={i:(p[(orig[i][a]+orig[i][b])%3],q[(orig[i][a]-orig[i][b])%3])for i in v}
  if any(i in w and w[i]!=x for i,x in X.items()):continue
  usage=Counter((G[i],t,y)for i,x in X.items()if i not in w for t,y in enumerate(x))
  if not all(n[m]>=c for m,c in usage.items()):continue
  loss=sum((v1-usage[m])**2 for m,v1 in n.items())
  if best==None or loss<best[0]:best=loss,X,usage
 if best==None:return False
 _,X,usage=best;w.update(X)
 for m,c in usage.items():n[m]-=c
 return True
def run():
 rng=random.Random(20261229);bank=pools()
 target=(-1,0,1,0,0,0)
 specialw=choose(bank,rng,target)
 from cross import solve
 g11=next(solve(groups[11],1))
 P=[v for v in parts(miss) if any(i not in specialw for i in v)]
 priority=[11,10,9,29,35,14,46,3,19,21,8,24,1,44,34,39,38,41,37,42,6,36,32,18,40,33,15]
 def order(v):return priority.index(owner[v[0]])if owner[v[0]]in priority else 100
 P.sort(key=order)
 fails=Counter()
 prefix={}
 for trial in range(400):
  if not prefix and trial and trial%50==0:specialw=choose(bank,rng,target)
  w=specialw.copy()
  n={(k,t,a):caps[k][a]for k in idx if k not in special for t in R for a in D}
  n[23,0,0]+=1;n[23,0,2]-=1
  q=rng.choice(perm);w.update({i:(a,q[b])for i,(a,b)in g11.items()})
  for i in g11:
   for t,a in enumerate(w[i]):n[G[i],t,a]-=1
  assert min(n.values())>=0
  for v in P:
   if prefix and order(v)<priority.index(34):continue
   if owner[v[0]]==34:
    if not prefix:prefix[0]=w.copy(),n.copy()
    w,n=prefix[0][0].copy(),prefix[0][1].copy()
   if owner[v[0]] in (34,41,36,33,15,39,37,40,42,18) and orth(v,w,n,rng):continue
   if not place(v,w,n,rng):
    fails[owner[v[0]]]+=1;break
  else:
   for k,v in idx.items():
    if k in special:continue
    fill=[[a for a in D for _ in range(n[k,t,a])]for t in R]
    for i in v:
     if i not in w:w[i]=(fill[0].pop(),fill[1].pop())
    assert not any(fill)
   assert change(w)==(0,)*6 and all(share(w[i],w[j])for i,j in miss)
   save('two','row s1 s2',[(i,*w[i])for i in rows])
   print('Success',trial,fails)
   save('twotrials','stopped_at_group count',sorted(fails.items())+[['success',1]])
   return
  if trial%5==0:print(trial,fails,flush=True)
 raise RuntimeError('unsolved')
if __name__=='__main__':run()
