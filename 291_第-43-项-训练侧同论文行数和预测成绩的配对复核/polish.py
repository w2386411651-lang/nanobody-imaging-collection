"""Reoptimize one column, preserving all required separations."""
from graph import *
from itertools import product
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
import random
B=range(3)
def load0(r,name):
 return {int(v[0]):tuple(map(int,v[1:]))for v in [x.split()for x in Path('tmp/'+name+str(r)+'.txt').read_text().splitlines()]}
def sig(r,z,t,h):return tuple(x for a,x in enumerate(z[h])if a!=t)
def pick(r,z,t,rng):
 D=range(38)
 tx={g:Counter(G[i]for i in V[g])for g in groups}
 x={(g,a):i for i,(g,a)in enumerate(product(groups,B))}
 u={(k,a):i+len(x)for i,(k,a)in enumerate(product(D,B))}
 m=len(u);d=len(x)+2*m
 row=[];col=[];num=[];lo=[];hi=[]
 def add(v,l,h):
  row.extend([len(lo)]*len(v));col.extend(v);num.extend(v.values());lo.append(l);hi.append(h)
 for g in groups:add({x[g,a]:1 for a in B},1,1)
 for a in B:
  add({u[k,a]:1 for k in D},213+int(a==0),213+int(a==0))
  for g,h in combinations(groups,2):
   if sig(r,z,t,g)==sig(r,z,t,h) and (r==4 or h in H[g]):add({x[g,a]:1,x[h,a]:1},0,1)
  for k in D:
   add({x[g,a]:tx[g][k]for g in groups if tx[g][k]}|{u[k,a]:-1},-640,0)
   add({u[k,a]:1,u[k,a]+m:-1},-640,cap[k][a])
 for k in D:
  size=sum(cap[k])
  add({u[k,a]:1 for a in B},size,size)
 obj=np.array([rng.uniform(-.006,.006)for _ in x]+[0.]*m+[1.]*m)
 mat=coo_matrix((num,(row,col)),shape=(len(lo),d)).tocsr()
 res=milp(obj,integrality=[1]*len(x)+[0]*(2*m),bounds=Bounds(0,[1]*len(x)+[640]*(2*m)),constraints=LinearConstraint(mat,lo,hi),options={'time_limit':4,'mip_rel_gap':0})
 if res.x is None:return False
 for g in groups:z[g]=z[g][:t]+(next(a for a in B if res.x[x[g,a]]>.5),)+z[g][t+1:]
 return round(res.fun)
def improve(r):
 rng=random.Random(20261229)
 z=load0(r,'best')
 fees=[0]*r;best=999
 for j in range(6):
  for t in rng.sample(range(r),r):
   f=pick(r,z,t,rng)
   if f:fees[t]=f
  print(j,fees,sum(fees),flush=True)
  if all(fees)and sum(fees)<best:
   best=sum(fees)
   Path('tmp/imp%d.txt'%r).write_text(''.join(str(g)+' '+' '.join(map(str,v))+'\n'for g,v in z.items()))
if __name__=='__main__':improve(int(sys.argv[1]))
