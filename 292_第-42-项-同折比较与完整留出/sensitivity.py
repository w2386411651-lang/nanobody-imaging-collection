"""Post hoc bounds when ignoring ties. In a clean process only."""
from common import *
import one,one_lower,local_two,twin27,cross,two
tie={tuple(map(int,a.values()))for a in read('source/equal')}
E=[e for e in miss if e not in tie]
assert len(E)==821 and set(locked)<=set(E)
assert not any(G[i]==G[j]==28 for i,j in tie)
for m in [one,one_lower,local_two,two]:m.miss=E
cross.adj=two.adj=graph(E)
for i,j in set(twin27.EDGES)&tie:
 twin27.NEIGHBORS[i].remove(j);twin27.NEIGHBORS[j].remove(i)
twin27.EDGES=[e for e in twin27.EDGES if e not in tie]
if __name__=='__main__':
 print('one',one_lower.min_cost(),flush=True)
 print('23',next(cross.solve(groups[11]),None),flush=True)
 for k in (28,33):
  b,p,c=local_two.cuts(k)
  print('small',k,b,len(p),list(p),flush=True)
 sols=list(twin27.solutions(3))
 print('27 budget3',len(sols),Counter(twin27.fee(twin27.profile(w))for w in sols))
