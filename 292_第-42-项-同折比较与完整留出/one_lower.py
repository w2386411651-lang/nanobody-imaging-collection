"""Integer lower bound for one round; no solver. Relax the global constraints."""
from one import *
def min_cost(chosen=None,verbose=False):
 groups=parts(miss)
 costs=[]
 for k,v in idx.items():
  if chosen!=None and k not in chosen:continue
  scope=tuple(j for j,a in enumerate(groups)if set(a)&set(v))
  vals=[sum(G[i]==k for i in groups[j])for j in scope]
  def penalty(decs,vals=vals,k=k):
   rec=[0]*3
   for n,c in zip(vals,decs):rec[c]+=n
   return cost(k,rec)
  if not scope:continue
  d={code:penalty(code)for code in product(D,repeat=len(scope))}
  if min(d.values())==max(d.values()):costs.append(((),{():min(d.values())}))
  else:costs.append((scope,d))
 pool=set().union(*(set(s)for s,d in costs))
 while pool:
  def near(x):return sorted(set().union(*(set(s)for s,d in costs if x in s))-{x})
  x=min(pool,key=lambda i:(len(near(i)),i))
  v=tuple(near(x));pool.remove(x)
  terms=[(tuple((v+(x,)).index(i)for i in s),d)for s,d in costs if x in s]
  costs=[(s,d)for s,d in costs if x not in s]
  result={}
  for code in product(D,repeat=len(v)):
   result[code]=min(sum(d[tuple(y[i]for i in positions)]for positions,d in terms) for y in (code+(a,)for a in D))
  if verbose:print(x,len(v),min(result.values()),max(result.values()))
  costs.append((v,result))
 return sum(d[()]for s,d in costs)
if __name__=='__main__':
 print('One round minimum required at least',min_cost())
