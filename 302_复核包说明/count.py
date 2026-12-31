"""Exact invariance check by eliminating inactive row pairs on the rank-compatible set."""
from itertools import permutations,combinations,product
from math import lcm,factorial
from solve import rows,expand,compile6,decide,mean,F,get,dump,write
def line(a,b,c,open_=False):
 return (*compile6(a,b,c),open_)
def opp(r):
 a,b,c,o=r
 return -a,-b,-c,False
def feasible(lines):
 # a s + b beta + c <=0, beta is raw baseline. Fourier-Motzkin in 2 dimensions.
 lo=[];hi=[];zero=[]
 for a,b,c,j in lines:
  if b>0:hi.append((a,b,c,j))
  elif b<0:lo.append((a,b,c,j))
  else:zero.append((a,c,j))
 left,ld,lop=0,1,True
 right,rd,rop=0,0,False
 def add(a,c,o):
  nonlocal left,ld,lop,right,rd,rop
  if a==0:return c<0 or(c==0 and not o)
  if a<0:
   d=c*ld+a*left
   if d>0:left,ld,lop=c,-a,o
   elif d==0:lop=lop or o
  else:
   d=a*right+c*rd
   if not rd or d>0:right,rd,rop=-c,a,o
   elif d==0:rop=rop or o
  return not rd or left*rd<right*ld or (left*rd==right*ld and not(lop or rop))
 for x in zero:
  if not add(*x):return None
 for a,b,c,o in lo:
  for r,t,u,h in hi:
   if not add(a*t-r*b,c*t-u*b,o or h):return None
 s=F(left+right,ld+rd)if rd else F(left+ld,ld)
 bottom=max(((-c-a*s)/b for a,b,c,j in lo),default=None)
 top=min(((-c-a*s)/b for a,b,c,j in hi),default=None)
 if bottom is None:base=(top or F(0))-1
 elif top is None:base=bottom+1
 else:base=(top+bottom)/2
 assert s>0 and all((a*s+b*base+c<0 if j else a*s+b*base+c<=0)for a,b,c,j in lines)
 return s,base
def instance(Q,h,d,H):
 D,b=expand(Q);delb=D*d
 X=[(1/x**h,j,tuple(y))for x,j,y in Q if x]
 n=len(X);k=len(X[0][2]);r=range(k);pool=[]
 if H is None:pool.append(line(0,1,-min(min(y)+delb for z,j,y in X),True))
 else:
  assert b<min(min(y)+delb for z,j,y in X)
  for z,_,a in X:
   for w,_,u in X:
    p=max(a)-delb-b;q=H*(min(u)+delb-b)
    pool.append(line(p-q,0,p*z-q*w))
 def edge(i,j,A,B):
  z,_,y=X[i];w,_,v=X[j]
  x=y[A]-delb;u=v[B]+delb
  if H is None:return line(x-u,w-z,x*z-u*w)
  return line(x-u,0,(x-b)*z-(u-b)*w)
 R=[tuple(sorted(r,key=y.__getitem__))for z,j,y in X]
 def pair(i,j,P,Q):
  return [edge(i,j,P[t],Q[t])for t in r]+[edge(j,i,Q[t],P[t])for t in r]
 universal=[]
 for i,j in permutations(range(n),2):
  pool.extend(edge(i,j,R[i][t],R[j][t])for t in r)
  universal.append(edge(i,j,R[i][-1],R[j][0]))
 return X,pool,universal,pair,edge,R
def count(tag,Q,h,d,H):
 X,base,all_edges,pair,edge,R=instance(Q,h,d,H)
 n=len(X);k=len(R[0]);perms=list(permutations(range(k)));identity=perms[0];m=len(perms)
 assert feasible(base) and not feasible(base+all_edges)
 # Keeping an equality (rather than strict violation) may retain unnecessary pairs, never discards a necessary pair.
 active=[]
 for i,j in combinations(range(n),2):
  if any(feasible(base+[opp(edge(u,v,R[u][-1],R[v][0]))]) for u,v in [(i,j),(j,i)]):active.append((i,j))
 deg={i:sum(i in e for e in active)for i in range(n)}
 nodes=sorted([i for i in deg if deg[i]],key=lambda t:-deg[t])
 print(tag,'active',len(nodes),len(active),[X[i][1]for i in nodes],flush=True)
 # One global renaming is immaterial. Branch only where some row pair could matter.
 cache={}
 def options(i,j,P,Q):
  key=i,j,P,Q
  if key not in cache:cache[key]=pair(i,j,P,Q)
  return cache[key]
 def group(L):
  return [x for i,j in active for x in options(i,j,L[i],L[j])]
 def compute(S,C):
  if not feasible(C):return 0
  undecided=[(i,j)for i,j in active if i not in S or j not in S]
  if not undecided:return m**(len(nodes)-len(S))
  guard=[edge(u,v,R[u][-1],R[v][0])for i,j in undecided for u,v in [(i,j),(j,i)]]
  if feasible(C+guard):return m**(len(nodes)-len(S))
  t=nodes[len(S)];cnt=0
  for perm in ([identity]if not S else perms):
   D=[q for i,j in undecided if i in S and j==t or j in S and i==t for q in options(i,j,S.get(i,perm),S.get(j,perm))]
   cnt+=compute({**S,t:perm},C+D)
  return cnt
 yes=compute({},base)*m**(n-len(nodes));total=m**(n-1)
 assert 0<yes<total
 I=[identity]*n;ok=bool(feasible(base+group(I)))
 found=[]
 for size in range(1,len(nodes)+1):
  for subset in combinations(sorted(nodes),size):
   for perm in product(perms[1:],repeat=size):
    L=I.copy()
    for i,u in zip(subset,perm):L[i]=u
    if bool(feasible(base+group(L)))!=ok:
     found.append((sum(t!=j for y in perm for j,t in enumerate(y)),L))
  if found:break
 changes,L=min(found)
 def evidence(N):
  # recheck using only the actual order, not the sorted lower bound
  only=base[:-n*(n-1)*k]+[t for i,j in combinations(range(n),2)for t in pair(i,j,N[i],N[j])]
  pt=feasible(only)
  if pt is None:
   core=only.copy()
   for q in only:
    remain=core.copy();remain.remove(q)
    if not feasible(remain):core=remain
   assert len(core)<=3
   return dict(feasible=False,core=core)
  s,b=pt
  if H is not None:b=mean(Q[0][2])
  e=expand(Q)[0]*d
  low=[max((y[N[i][r]]-b-e)*(s+z)for i,(z,_,y)in enumerate(X))for r in range(k)]
  top=[min((y[N[i][r]]-b+e)*(s+z)for i,(z,_,y)in enumerate(X))for r in range(k)]
  lam=min(top)
  a=[max(lam,u)/s for u in low]
  assert min(a)>0 and (H is None or max(a)<=H*min(a))
  for i,(z,_,y)in enumerate(X):
   for r in range(k):assert abs(b+a[r]*s/(s+z)-y[N[i][r]])<=e
  return dict(feasible=True,s=s,b=b,amplitudes=a)
 old=evidence(I);new=evidence(L)
 assert old['feasible']==ok and new['feasible']!=ok
 swap={X[t][1]:[i+1 for i in v]for t,v in enumerate(L)if v!=identity}
 print(yes,total,swap)
 return dict(yes=yes,total=total,original=old,altered=new,new_order=swap,active_pairs=[(X[i][1],X[j][1])for i,j in active],minimum_rows=len(swap),minimum_cells_at_minimum_rows=changes)
def main():
 res={};P=get('panels')
 for tag,v in get('ordering').items():
  if v['codes']not in ('100','110'):continue
  z=count(tag,rows(P[v['key']]),v['h'],F(v['d']),F(v['H'])if v['H']else None)
  assert z['original']['feasible']==(v['codes']=='110')
  res[tag]=z
 dump('counts',res)
if __name__=='__main__':main()
