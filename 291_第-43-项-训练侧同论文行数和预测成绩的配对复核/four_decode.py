from fourcode import *
W={int(r[0]):tuple(map(int,r[1:]))for r in (l.split()for l in open("tmp/four_candidate.txt"))}
def create(W):
 assert set(W)==set(J) and len(set(W.values()))==56
 row={i:[]for i in U}
 costs=[]
 for t in range(4):
  labels={i:W[src[i]][t]for i in I}
  x=Counter(labels[i]for i in labels if G[i]in range(10,37))
  shift={a:x[a]-sum(C[k,a]for k in range(10,37))for a in D}
  e=next(a for a in D if shift[a]==1)
  assert shift[W[387][t]]==-1
  for k in K:
   if 10<=k<=36:continue
   need=[C[k,a]for a in D]
   if k==7:
    need[e]-=1;need[W[387][t]]+=1
   for i in I:
    if G[i]==k:need[labels[i]]-=1
   assert min(need)>=0
   pool=[a for a,n in enumerate(need)for _ in range(n)]
   for i in U:
    if G[i]==k and i not in labels:labels[i]=pool.pop()
   assert not pool
  assert Counter(labels.values())=={0:214,1:213,2:213}
  for i in U:row[i].append(labels[i])
  costs.append(sum(max(0,sum(labels[i]==a and G[i]==k for i in U)-c)for (k,a),c in C.items()))
 print(costs,sum(costs))
 out('four_plan','row s1 s2 s3 s4',[(i,*row[i])for i in U])
create(W)
