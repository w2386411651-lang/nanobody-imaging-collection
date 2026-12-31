from membership import *
from itertools import product
from collections import Counter
J=sorted(set(src.values()));K=sorted(set(G.values()));D=range(3)
V={j:[i for i in I if src[i]==j]for j in J}
H={j:Counter(G[i]for i in v)for j,v in V.items()}
C={(k,a):sum(G[i]==k and F[i][0]==a for i in U)for k,a in product(K,D)}
fees={j:tuple(sum(max(0,n-C[k,a])for k,n in H[j].items())for a in D)for j in J}
A=[404,290,242,226,257,472,340];B=[495,446,538,557,215,315,322,337,380,390,399,532]
def fee(W):
 return sum(max(0,sum(H[j][k]for j,a in W.items()if a==f)-c)for (k,f),c in C.items())
def configs(sub,budget):
 room=C.copy();res=[];W={}
 def go(p,fee):
  if fee+sum(min(fees[j])for j in sub[p:])>budget:return
  if p==len(sub):
   res.append(W.copy());return
  j=sub[p]
  for a in D:
   old={(k,a):room[k,a]for k in H[j]}
   z=sum(max(0,n-room[k,a])for k,n in H[j].items())
   for k,n in H[j].items():room[k,a]=max(0,room[k,a]-n)
   W[j]=a;go(p+1,fee+z);room.update(old)
 go(0,0)
 return res
A1=A+[575,202,331,384,570,310]
B1=B+[442,393,426,197,198,211,225,287,302,403]
A2=A1+[523,194,283,285,209,213,286,587,566,455,520,336]
C1=[j for j in J if j not in A2+B1]
from itertools import combinations_with_replacement
def lists(sub,b,delta):
 R=configs(sub,b+delta)
 V={x:[]for x in range(delta+1)}
 for w in R:V[fee(w)-b].append(tuple(w[j]for j in sub))
 return V
def match(V,p):
 n=len(V[0][0]);m=len(V[p[3]])
 M={(i,j):sum(1<<k for k,y in enumerate(V[p[3]])if y[i]!=y[j])for i in range(n)for j in range(i)}
 def go(y,i,id,pairs):
  if i==3:
   x=(1<<m)-(1 if p[2]!=p[3]else 1<<id)
   for key in pairs:
    x &= M[key]
    if not x:return
   while x:
    z=x&-x;x-=z
    yield y+[V[p[3]][z.bit_length()-1]]
  else:
   for k in range(0 if i==0 or p[i]!=p[i-1]else id,len(V[p[i]])):
    t=V[p[i]][k];q=[(a,b)for a,b in pairs if t[a]==t[b]]
    if i>=1 and len(q)>n*(3**(3-i)-1)//2:continue
    yield from go(y+[t],i+1,k,q)
 yield from go([],0,0,[(i,j)for i in range(n)for j in range(i)])
def possible(s,W,others,ignore_zero=False):
 allcodes=set(zip(*W))|({(0,0,0,0)} if not ignore_zero else set())
 if len(allcodes)<len(s)+int(not ignore_zero):return False
 X=[dict(zip(s,w))for w in W]
 def go(k):
  if k==len(others):return True
  j=others[k];z=min(fees[j])
  L=[[a for a in D if fees[j][a]==z and fee(w|{j:a})==fee(w)+z]for w in X]
  for t in product(*L):
   if t in allcodes:continue
   for w,a in zip(X,t):w[j]=a
   allcodes.add(t)
   if go(k+1):return True
   allcodes.remove(t)
   for w in X:del w[j]
  return False
 return go(0)
from itertools import permutations
def admissible(sub,b,d,allowed):
 V=lists(sub,b,d)
 for p in allowed:
  for w in match(V,p):
   if (0,0,0,0) not in zip(*w):yield w
from functools import lru_cache
def increments(W):
 return tuple(sum(len(V[j])for j,f in W.items()if j in J0 and f==a)for a in D)
X=[214,348,430,572];J0=[j for j in J if 10<=min(H[j])<=36]
Y=[194,523,283,285,209,213,286,587,566,455,520,336]+X
@lru_cache(None)
def expand(ax):
 W=dict(zip(A1,ax));room=C.copy()
 for j,a in W.items():
  for k,n in H[j].items():room[k,a]=max(0,room[k,a]-n)
 L=defaultdict(list)
 def go(p):
  if p==len(Y):
   for u,v in permutations(D,2):
    f=tuple(sum(C[k,a]for k in K if 10<=k<=36)-increments(W)[a]-int(u==a)+int(v==a)for a in D)
    L[f].append(tuple(W[j]for j in Y)+(u,))
   return
  j=Y[p]
  for a in D:
   if sum(max(0,n-room[k,a])for k,n in H[j].items())!=min(fees[j]):continue
   old={(k,a):room[k,a]for k in H[j]}
   for k,n in H[j].items():room[k,a]=max(0,room[k,a]-n)
   W[j]=a;go(p+1);room.update(old)
 go(0);return L
def build(vals):
 import numpy as np
 from scipy.optimize import milp,Bounds,LinearConstraint
 from scipy.sparse import csr_matrix
 T=range(4);groups=list(product(J0+[387],T,D));L=A1+B1;R=[j for j in J0+[387]if j not in L];P=list(product(D,repeat=4));N=len(vals)
 Z={(j,p):q+N for q,(j,p)in enumerate(product(R,P))}
 O={r:q+N+len(Z)for q,r in enumerate(product(range(10,37),T,D))}
 extra={r:q+N+len(Z)+len(O)for q,r in enumerate(product(T,D))}
 n=N+len(Z)+len(O)+12
 loads=defaultdict(dict)
 for id,w in enumerate(vals):
  for j,code in w.items():
   for t,c in enumerate(code):loads[j,t,c][id]=1
 for (j,p),k in Z.items():
  for t,c in enumerate(p):loads[j,t,c][k]=1
 mat=[];lo=[];hi=[]
 def add(row,l,h):
  mat.append(row);lo.append(l);hi.append(h)
 add({i:1 for i in range(N)},1,1)
 for j in R:add({Z[j,p]:1 for p in P},1,1)
 for p in P:add({i:1 for i,w in enumerate(vals)if p in w.values()}|{Z[j,p]:1 for j in R},0,1)
 for (k,t,a),ix in O.items():
  row=Counter()
  for j in J0:
   for b in loads[j,t,a]:row[b]+=H[j][k]
  row[ix]=-1;add(row,-np.inf,C[k,a])
 for t in T:
  add({extra[t,a]:1 for a in D},1,1)
  for a in D:
   add({extra[t,a]:1}|loads[387,t,a],0,1)
   row=Counter()
   for j in J0:
    for b in loads[j,t,a]:row[b]+=len(V[j])
   row.update(loads[387,t,a]);row[extra[t,a]]=-1
   c=sum(C[k,a]for k in range(10,37));add(row,c,c)
 obj=np.zeros(n)
 for ix in O.values():obj[ix]=1
 st=csr_matrix([[r.get(k,0)for k in range(n)]for r in mat])
 ub=np.ones(n)
 for ix in O.values():ub[ix]=640
 res=milp(obj,integrality=np.ones(n),bounds=Bounds(0,ub),constraints=LinearConstraint(st,lo,hi),options={'time_limit':30,'mip_rel_gap':0.01})
 print(res.message,res.fun,flush=True)
 if res.x is None:return
 ans=vals[np.argmax(res.x[:N])].copy()
 for (j,p),k in Z.items():
  if res.x[k]>.5:ans[j]=p
 pool=[p for p in P if p not in ans.values()]
 for j in J:
  if j not in ans:ans[j]=pool.pop()
 print('fee',[fee({j:p[t]for j,p in ans.items()})for t in T])
 with open('tmp/four_candidate.txt','w')as f:
  for j in J:print(j,*ans[j],file=f)
a=[W for W in admissible(A1,19,5,[(0,0,1,4),(0,1,1,3),(0,0,2,3)])if possible(A1,W,[194,523,283,285,209,213,286])]
b=list(admissible(B1,10,3,[(0,0,0,3),(0,0,1,2),(0,1,1,1)]))
vals=[];KK=0
for x in a:
 H0=set(zip(*x))
 for y in b:
  for t in set(permutations(y)):
   if H0.isdisjoint(zip(*t)):
    KK+=1
    assert len(Y)==16
    vals.append(dict(zip(A1+B1,zip(*(a+b for a,b in zip(x,t))))))
print(len(a),len(b),KK)

build(vals)
