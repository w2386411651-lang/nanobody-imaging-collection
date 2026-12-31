"""One new split that keeps every connected set of documented DOI memberships intact."""
from article import *
from one import parts
M=read('source/multiple')
assert hashlib.sha256(Path('source/multiple.csv').read_bytes()).hexdigest()=='2d0977c030ce054b2b4af5a171108ab0e071ef23f2e1b4a84eb35a63b2363033'
wide={k:list(v)for k,v in papers.items()}
for r in M:
 k=next(k for k,v in title.items()if v==r['doi'])
 wide[k].append(int(r['row']))
edges=[(v[0],i)for v in wide.values()for i in v[1:]]
parts0=parts(edges)
comp={i:v for v in parts0 for i in v}
mapped405=set().union(*map(set,wide.values()))
linked=parts0+[[i]for i in sorted(mapped405-set(comp))]
assert len(linked)==56 and len(mapped405)==405 and len(comp)==394
def exact(vv):
 import one_lower
 tmp=one_lower.parts
 try:
  one_lower.parts=lambda e:[v for v in vv if len(v)>1]
  return one_lower.min_cost()
 finally:one_lower.parts=tmp
def run():
 import whole
 q={k+1:v for k,v in enumerate(parts0)}
 whole.papers=q
 whole.hist={k:Counter(G[i]for i in v)for k,v in q.items()}
 whole.lb={k:tuple(sum(max(0,m-caps[g][a])for g,m in whole.hist[k].items())for a in D)for k in q}
 cost=exact(parts0)
 print('cost',cost,'components',len(linked),len(comp),flush=True)
 whole.build(1,cost,list(q),'paper_linked')
if __name__=='__main__':run()
