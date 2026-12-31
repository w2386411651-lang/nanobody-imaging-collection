"""Whole mapped source holdout. Only anonymous labels and paper membership."""
from common import *
pn=defaultdict(list)
for r in read("source/papers"):pn[r['doi']].append(int(r['row']))
papers={k+1:v for k,v in enumerate(pn.values())}
pid={i:k for k,v in papers.items()for i in v}
title={k:d for k,d in enumerate(pn,1)}
def anyfull(v,W):
 return tuple(t+1 for t in range(len(W[v[0]]))if len({W[i][t]for i in v})==1)
required=[k for k,v in papers.items() if not anyfull(v,orig)]
hist={k:Counter(G[i]for i in v)for k,v in papers.items()}
lb={k:tuple(sum(max(0,m-caps[g][a])for g,m in hist[k].items())for a in D)for k in papers}
def lower1():
 import one_lower
 vv=[papers[k] for k in required]
 old=one_lower.parts
 try:
  one_lower.parts=lambda e:vv
  return one_lower.min_cost()
 finally:one_lower.parts=old
if __name__=='__main__':
 print('required',len(required),'unattainable',sum(min(lb[k])>0 for k in required),'sum',sum(min(lb[k])for k in required),flush=True)
 print('lb1',lower1())
