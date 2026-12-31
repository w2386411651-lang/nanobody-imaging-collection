from groups import *
def buckets():
 total={r['source']:int(r['eligible'])for r in read('by_source')if r['mode']=='study'and r['kind']=='pair'}
 b=bins('study');z=[]
 for k,v in b.items():
  d=Counter(G[i]for i in v)
  y=[sum(max(0,n-Q[g,f])for g,n in d.items())for f in T]
  z.append((k,min(v),len(v),total[k],*y,min(y),total[k]if min(y)==0 else 0,total[k]if min(y)==0 and len(v)>2 else 0))
 return z
def goalset():
 return {r[0]:bins('study')[r[0]]for r in buckets()if r[-2]}
def solve():
 import numpy as np
 from scipy.optimize import milp,LinearConstraint,Bounds
 z=goalset();V=list(product(z,T))
 weights={r[0]:r[-2]for r in buckets()}
 C=[];B=[]
 for k in z:C.append([int(a==k)for a,f in V]);B.append(1)
 for g,f in product(H,T):
  C.append([(f==e)*sum(G[i]==g for i in z[a])for a,e in V]);B.append(Q[g,f])
 for i in U:
  if sum(i in s for s in z.values())>1:raise ValueError('eligible sources intersect, use explicit row variables')
 res=milp([-weights[a]for a,e in V],integrality=1,bounds=Bounds(0,1),constraints=LinearConstraint(C,0,B))
 print(res.fun,res.message)
 x={a:e for (a,e),v in zip(V,res.x)if v>0.5}
 print('missing',[a for a in z if a not in x])
 return {i:x[a] for a in x for i in z[a]}
def fill(x):
 count=Counter((G[i],f)for i,f in x.items())
 for g in H:
  rows=[i for i in U if i not in x and G[i]==g]
  take=[f for f in T for _ in range(Q[g,f]-count[g,f])]
  assert len(rows)==len(take)
  x.update(zip(rows,take))
 return x
if __name__=='__main__':
 save('ceiling','source first size pairs outside0 outside1 outside2 minimum possible direct_possible',buckets())
 x=fill(solve())
 save('fixed','row fold',[(i,x[i])for i in U])
