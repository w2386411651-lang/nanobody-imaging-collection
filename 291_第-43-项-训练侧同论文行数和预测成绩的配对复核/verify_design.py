"""Verify the separation claim and test every feasible equal-cardinality donor profile."""
from graph import *
from functools import lru_cache
from itertools import product
def replacement(v,donors):
 def delta(i):return tuple(int(F[i][t]==a)for t in range(3)for a in range(3))
 n=len(v)
 if len(donors)<n:return None
 want=tuple(map(sum,zip(*(delta(i)for i in v))))
 by=defaultdict(list)
 for i in donors:by[delta(i)].append(i)
 Z=sorted(by);L=len(Z)
 upper=[(0,)*9 for t in range(L+1)]
 for t in reversed(range(L)):upper[t]=tuple(x+y*len(by[Z[t]])for x,y in zip(upper[t+1],Z[t]))
 @lru_cache(None)
 def go(t,remain):
  if not any(remain):return ()
  if t==L or any(x>y for x,y in zip(remain,upper[t])):return None
  z=Z[t];mx=min([len(by[z])]+[x for x,y in zip(remain,z)if y])
  for u in range(mx,-1,-1):
   a=go(t+1,tuple(x-u*y for x,y in zip(remain,z)))
   if a is not None:return tuple(by[z][:u])+a
  return None
 return go(0,want)
def check(n):
 z=read(n)
 w={int(x['row']):tuple(map(int,list(x.values())[1:]))for x in z}
 assert len(w)==len(z)==640 and sorted(w)==list(U)
 r=len(w[1]);tally=[]
 assert r==(4 if n=='design4'else 3)
 for t in range(r):
  assert Counter(w[i][t] for i in U)=={0:214,1:213,2:213}
  cost=sum(max(0,sum(w[i][t]==a and G[i]==k for i in U)-c)for k in cap for a,c in enumerate(cap[k]))
  tally.append(cost)
 assert all(len({w[i]for i in v})==1 for v in V.values())
 assert all(w[i]!=w[j]for i in I for j in U if src[i]!=src.get(j)and (r==4 or F[i]==F[j]))
 counts=[]
 for subset in (I,U):
  match=[]
  for k,v in Q.items():
   g=src[min(v)]
   pool=[j for j in subset if src.get(j)!=g and w[j]==w[g]]
   rows=replacement(v,pool)
   if rows is not None:
    assert len(set(rows))==len(v)
    assert all(Counter(F[i][t]for i in v)==Counter(F[i][t]for i in rows)for t in range(3))
    match.append((k,rows))
  counts.append(len(match))
  if n!='design3':assert not match
  elif subset==I:assert [k for k,v in match]==[6,35]
  print(n,'pool',len(subset),'possible substitutions',len(match),match[:3])
 print(n,tally,sum(tally),len(set(w[i]for i in I)))
 return [n,r,*tally,*(['']if r==3 else []),sum(tally),*counts]
if __name__=='__main__':
 c=clique()
 assert len(c)>=10 and all(b in H[a]for a,b in combinations(c,2))
 print('mutually conflicting sources',c)
 out('cost','table rounds round1 round2 round3 round4 sum possible405 possible640',[check(n)for n in ('design3','strong3','design4')])
