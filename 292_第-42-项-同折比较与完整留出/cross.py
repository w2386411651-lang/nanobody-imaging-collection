from common import *
adj=graph(miss)
R=range(2)
from twin27 import MASKS,supported,MATCHES,CODES
def solve(V,allow=0,allsols=False):
 ks={k:[i for i in V if G[i]==k]for k in {G[i]for i in V}}
 cnt=Counter()
 def go(d):
  cnt['nodes']+=1
  if cnt['nodes']%100000==0:print(cnt,flush=True)
  lo=0
  for k,v in ks.items():
   if k!=23 and not allow:continue
   for t in R:
    for a in D:
     I=MASKS[t][a]
     l=sum(d[i]&I==d[i]for i in v)
     lo+=max(0,l-caps[k][a])
     if lo>allow:return
  x=min((i for i in V if d[i].bit_count()>1),key=lambda i:(G[i]!=23,d[i].bit_count(),-len(adj[i]),i),default=None)
  if x is None:
   cnt['solutions']+=1
   yield {i:CODES[m.bit_length()-1]for i,m in d.items()};return
  for b in range(9):
   z=1<<b
   if not d[x]&z:continue
   new=d.copy();new[x]=z;stack=[x]
   while stack:
    i=stack.pop();m=supported(new[i])
    for j in adj[i]:
     if j not in new:continue
     p=new[j]&m
     if not p:break
     if p!=new[j]:new[j]=p;stack.append(j)
    else:continue
    break
   else:yield from go(new)
 yield from go(dict.fromkeys(V,511))
 print('done',cnt,flush=True)
if __name__=='__main__':
 assert next(solve(groups[11]),None) is None
 print("Stratum 23 needs at least one position, even if other strata are unconstrained.")
