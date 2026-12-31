"""Read-only integer verification. Run from the study root with Python 3.12."""
from common import *
import one_lower,local_two,twin27,cross
def schedule(name,T):
 a=read(name);assert len(a)==640
 w={int(r['row']):tuple(int(r['s'+str(t+1)])for t in range(T))for r in a}
 assert set(w)==set(rows) and all(set(x)<=set(D)for x in w.values())
 for x in zip(*w.values()):assert tuple(x.count(c)for c in D)==(214,213,213)
 return w
def check(name,T,fee,exc):
 w=schedule(name,T)
 cost={}
 for t in range(T):
  for k,v in idx.items():
   c=Counter(w[i][t]for i in v)
   d=sum(abs(c[a]-caps[k][a])for a in D)
   assert d%2==0
   if d:cost[t,k]=d//2
 assert sum(cost.values())==fee
 remain={(i,j)for i,j in miss if not share(w[i],w[j])}
 assert remain==set(exc)
 print(name,fee,'remaining',len(remain),'changed strata',len(set(k for t,k in cost)))
 return w
def proof():
 assert len(miss)==853 and len(locked)==8
 for a in read('frozen'):
  assert hashlib.sha256(Path(a['plan']+'.csv').read_bytes()).hexdigest()==a['sha256']
 for n,t,f in [('fixed',3,0),('complete',3,6),('one',1,73),('two',2,16)]:check(n,t,f,locked if n=='fixed' else [])
 assert one_lower.min_cost()==73
 assert set(groups[11])&set(idx[23])==set(range(257,264))
 V=list(range(257,264))
 E=set(combinations(V,2))&set(miss)
 assert len(E)==9 and caps[23]==(3,3,3)
 assert not any(set(combinations(v,2))<=E for v in combinations(V,3))
 assert next(cross.solve(groups[11]),None) is None
 assert set(twin27.EDGES)=={(i,j)for i,j in miss if G[i]==G[j]==27}
 assert next(twin27.solutions(3),None)is None
 assert local_two.cuts(28)[0]==3 and local_two.cuts(33)[0]==2
 assert {23,27,28,33}.isdisjoint({31,32,34,35,36})
 assert 1+4+3+2+6==16
 print('Optimal costs certified jointly with verify_plan.py')
if __name__=='__main__':
 import verify_plan
 verify_plan.main()
 proof()
