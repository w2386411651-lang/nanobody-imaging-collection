"""Generate paired strict and minimum-cost repairs with a common prefix."""
from search import find
from repair import *
def solve():
 info=[]
 for trial in range(20):
  seed=20261229+trial
  w,step,b,left=find(3,seed)
  W={i:w[i]for i in rows};sols=list(repair(W))if not left else []
  info.append([seed,step,len(left),len(sols)])
  if sols:
   z,edits=sols[0]
   # Put the only modified round last; better of the two identical-prefix orders first.
   t={t for i,t,h in edits};assert len(t)==1 and len(edits)==6
   order=sorted(set(D)-t,key=lambda x:-sum(W[i][x]==W[j][x]for i,j in need))+list(t)
   for name,a in [('fixed',W),('complete',z)]:
    save(name,'row s1 s2 s3',[(i,*(a[i][x]for x in order))for i in rows])
   save('moves','row stratum round before after',[(i,G[i],order.index(t)+1,W[i][t],h)for i,t,h in edits])
   print(info,order,edits)
   save('attempts','seed steps residual local_repairs',info)
   return
 raise RuntimeError('target not met')
if __name__=='__main__':solve()
