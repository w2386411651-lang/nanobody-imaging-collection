"""Integer lower certificate for four new rounds with unique codes for 56 connected groups.

Each group contributes its rows to one test fold per round. If two groups have the
same four labels they violate the constraint. The groups in A1 and B1 have small
single-round feasible sets close to the cost floor. For each set enumerate all
single-round assignments, keeping one representative for each pair-coincidence
mask at each cost. A four-round tuple is valid exactly when its four masks have
empty intersection. Assignments of other groups, unmapped rows and fold totals
are deliberately relaxed. Since (x+y-c)_+ >= (x-c)_+ + (y-c)_+ for nonnegative
arguments, certified bounds for disjoint sets of groups can be added.
Run python -B fourcode.py in the study folder. Standard library only.
"""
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

A1=A+[575,202,331,384,570,310]
B1=B+[442,393,426,197,198,211,225,287,302,403]
from itertools import combinations_with_replacement
def masks(s,b,e,verbose=False):
 R={i:{}for i in range(e+1)}
 room=C.copy();W={}
 def go(p,fee,mask):
  # Adding a group costs at least its minimum charge in an empty round.
  if fee+sum(min(fees[j])for j in s[p:])>b+e:return
  if p==len(s):
   assert fee>=b
   R[fee-b][mask]=tuple(W.values());return
  j=s[p]
  for a in D:
   old={(k,a):room[k,a]for k in H[j]}
   z=sum(max(0,n-room[k,a])for k,n in H[j].items())
   for k,n in H[j].items():room[k,a]=max(0,room[k,a]-n)
   W[j]=a
   # Append p new bits, one for each earlier group in this same fold.
   m=sum(1<<q for q,i in enumerate(s[:p])if W[i]==a)
   go(p+1,fee+z,(mask<<p)|m)
   room.update(old)
 go(0,0,0)
 if verbose:print('counts',list(map(len,R.values())),flush=True)
 return R
def bound(s,b,e,verbose=False):
 R=masks(s,b,e,verbose)
 for z in range(e+1):
  for p in combinations_with_replacement(range(z+1),4):
   if sum(p)!=z:continue
   M=[list(R[a])for a in p]
   if verbose:print('trying',p,flush=True)
   for x in {a&b for a in M[0]for b in M[1]}:
    for y in {x&c for c in M[2]}:
     if any(y&d==0 for d in M[3]):return z,p
 return e+1,None

def verify():
 assert len(J)==56 and len(set(A1+B1))==len(A1+B1)==35
 rest=[j for j in J if j not in A1+B1]
 assert len(rest)==21 and sum(min(fees[j]) for j in rest)==48
 # Each set has one nonempty lowest cost level and no cheaper assignment.
 # If total excess < 5 (or < 3), each single-round excess must be in the
 # enumerated range. Sorting the rounds preserves mask intersection.
 u,p=bound(A1,19,4,True);v,q=bound(B1,10,2,True)
 assert u==5 and p is None and v==3 and q is None
 print('Four-round cost at least',4*(19+10+48)+u+v)
if __name__=='__main__':verify()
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

def stronger():
 # If equality, A1,B1 cost exactly 5,3 above baseline. Every other
 # component must pay its floor. In particular 214 has code 0000.
 v=list(admissible(A1,19,5,[p for p in combinations_with_replacement(range(6),4) if sum(p)==5]))
 a=[w for w in v if possible(A1,w,[194,523,283,285,209,213,286])]
 b=list(admissible(B1,10,3,[p for p in combinations_with_replacement(range(4),4) if sum(p)==3]))
 assert len(a)==1 and len(b)==160
 # All rows in strata 10..36 are mapped. Elsewhere, only 387 has
 # nonzero excess (one position from q to u). Thus total fold counts
 # in 10..36 must compensate exactly for this shift. expand enumerates
 # each remaining component at minimum marginal cost.
 assert all(i in I for i in U if 10<=G[i]<=36)
 assert sorted(set(J)-set(J0))==[219,288,311,339,387]
 assert set(A1+B1+Y)==set(J0) and len(A1+B1+Y)==len(J0)
 count=0
 for x in a:
  for y in b:
   for t in set(permutations(y)):
    if not set(zip(*x)).isdisjoint(zip(*t)):continue
    count+=1
    assert not all(expand(ax)[increments(dict(zip(B1,by)))]for ax,by in zip(x,t))
 assert count==24
 print('All 24 joint compatible A1/B1 tuples fail fold totals. Lower bound: 317.')
if __name__=='__main__':stronger()
def check_table():
 records=read('four_plan')
 w={int(r['row']):tuple(int(r['s'+str(t+1)])for t in range(4))for r in records}
 assert len(records)==len(w)==640 and set(w)==set(U)
 assert all(len({w[i]for i in V[j]})==1 for j in J)
 assert len({w[j]for j in J})==56
 amount=[]
 for t in range(4):
  assert Counter(w[i][t]for i in U)=={0:214,1:213,2:213}
  hist=Counter((G[i],w[i][t])for i in U)
  amount.append(sum(max(0,hist[k,a]-C[k,a])for k,a in C))
 print('Feasible four-round charges:',amount,sum(amount))
 assert sum(amount)<=324
if __name__=='__main__':check_table()
