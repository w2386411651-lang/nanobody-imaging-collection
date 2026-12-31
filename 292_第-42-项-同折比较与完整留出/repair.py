"""Cost-6 candidate moves to repair strictly impossible comparisons. No outcomes used."""
from common import *
def get(name='strict'):
 return {int(r['row']):[int(r[k])for k in ['s1','s2','s3']]for r in read(name)}
def check(W,edges):return [(i,j)for i,j in edges if not share(W[i],W[j])]
def repair(W):
 # The four disjoint sets of rows have original additional-fold labels (0,1,2), (0,1,2), (1,2),(any two distinct).
 options=[]
 for v in [[566,567,569],[572,573,574],[580,586],[560,561]]:
  opt=[]
  for r in D:
   for lab in {W[i][r]for i in v}:
    changes=[(i,r,lab)for i in v if W[i][r]!=lab]
    w={i:x.copy()for i,x in W.items()}
    for i,t,h in changes:w[i][t]=h
    if not check(w,need):opt.append(changes)
  options.append(opt)
 for pick in product(*options):
  edits=sum(pick,[])
  changes=Counter()
  for i,t,h in edits:changes[t,h]+=1;changes[t,W[i][t]]-=1
  if not any(changes.values()):
   Z={i:x.copy()for i,x in W.items()}
   for i,t,h in edits:Z[i][t]=h
   assert not check(Z,miss)
   yield Z,edits
if __name__=='__main__':
 W=get();assert not check(W,need)
 sols=list(repair(W));print('choices',len(sols))
 if sols:
  Z,edits=sols[0]
  print(edits);save('repair','row s1 s2 s3',[[i,*Z[i]]for i in rows])
