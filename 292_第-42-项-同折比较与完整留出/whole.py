"""Construct additional partitions meeting a prescribed total quota cost bound."""
from article import *
def build(R,bound,subset=None,name=None,allrounds=False):
 import numpy as np
 from scipy.optimize import milp,LinearConstraint,Bounds
 from scipy.sparse import csr_matrix
 H=range(R)
 A=required if subset is None else subset
 P=[(k,t,a)for k in A for t in H for a in D if bound!=sum(min(lb[k])for k in A)or lb[k][a]==min(lb[k])]
 C=list(product(idx,H,D))
 X={z:i for i,z in enumerate(P)};N={z:i+len(P)for i,z in enumerate(C)}
 M=len(C);d=len(P)+2*M
 mat=[];lo=[];hi=[]
 def add(row,m,u):
  mat.append([row.get(i,0)for i in range(d)]);lo.append(m);hi.append(u)
 for k in A:
  if allrounds:
   for t in H:add({i:1 for (q,r,f),i in X.items()if k==q and r==t},1,1)
  else:add({i:1 for (q,r,f),i in X.items()if k==q},1,1)
 for t in H:
  for a in D:add({N[g,t,a]:1 for g in idx},213+int(a==0),213+int(a==0))
  for g in idx:
   add({N[g,t,a]:1 for a in D},len(idx[g]),len(idx[g]))
   for a in D:
    z=N[g,t,a]
    add({i:hist[k][g] for (k,r,f),i in X.items()if r==t and f==a}|{z:-1},-np.inf,0)
    add({z:1,z+M:-1},-np.inf,caps[g][a])
 add({i+M:1 for i in N.values()},0,bound)
 sol=milp(np.zeros(d),integrality=np.ones(d),bounds=Bounds(0,[1]*len(P)+[640]*(2*M)),constraints=LinearConstraint(csr_matrix(mat),lo,hi),options={'time_limit':35,'mip_rel_gap':0})
 print(name,R,bound,sol.message,flush=True)
 if sol.x is None:return
 x=np.rint(sol.x).astype(int)
 w={i:[]for i in rows}
 for t in H:
  used={i:a for (k,r,a),j in X.items()if r==t and x[j]for i in papers[k]}
  for g,v in idx.items():
   pool=[i for i in v if i not in used]
   for a in D:
    r=x[N[g,t,a]]-sum(used.get(i)==a for i in v)
    assert r>=0
    for h in range(r):used[pool.pop()]=a
   assert not pool
  for i in rows:w[i].append(used[i])
  assert Counter(used.values())=={0:214,1:213,2:213}
 assert all(anyfull(papers[k],w)for k in A)
 c=sum(max(0,sum(w[i][t]==a for i in idx[g])-caps[g][a])for g,t,a in C)
 print('actual fee',c)
 assert c<=bound
 save(name,'row '+' '.join('s'+str(t+1)for t in H),[(i,*w[i])for i in rows])
if __name__=='__main__':
 build(1,74,name='paper1')
 build(2,70,name='paper2')
 build(1,0,[k for k in required if min(lb[k])==0],'paper0')
 build(1,75,[k for k,v in papers.items()if len(v)>1],'paper_all')
