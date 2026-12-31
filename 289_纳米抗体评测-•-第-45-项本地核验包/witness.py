"""Trace every double reversal for seven deletions from the strict sample."""
from common import *
def witness():
 active=[v for k,v in table(s64).items()if k.startswith('10.') and any(inner(i,j)for i,j in scope(v))]
 # Every row in the strict sample outside the six papers is irrelevant to the signs.
 # A 7-deletion reversal involving any such row would also be possible with <=6.
 assert all(int(r['neg_neg'])==0 for r in read('strict_joint') if int(r['keep'])>=58)
 blocks=[]
 for g in sorted(active,key=len):
  z=defaultdict(list)
  for d in range(min(len(g),7)+1):
   for omitted in combinations(g,d):
    keep=set(g)-set(omitted)
    p=[(i,j)for i,j in scope(sorted(keep))if inner(i,j)]
    _,x,y=totals(p)
    z[(d,Fr(x-y,len(p) or 1),x-y)].append(omitted)
  blocks.append(z)
 from functools import lru_cache
 @lru_cache(None)
 def limit(index,d,k):
  if index==len(blocks):return 0 if d==0 else 10000
  return min(s[k]+limit(index+1,d-s[0],k)for s in blocks[index]if s[0]<=d)
 def walk(j,left,A,B,choices):
  if A+limit(j,left,1)>=0 or B+limit(j,left,2)>=0:return
  if j==len(blocks):
   assert left==0
   for parts in product(*choices):yield tuple(sorted(sum(parts,())))
  else:
   for (d,a,b),s in blocks[j].items():
    if d<=left:yield from walk(j+1,left-d,A+a,B+b,choices+[s])
 lists=sorted(walk(0,7,Fr(0),0,[]));assert len(set(lists))==len(lists)==144
 rows=[]
 for m,r in enumerate(lists,1):
  paper=defaultdict(list)
  for i,j in scope(sorted(set(s64)-set(r))):
   if inner(i,j):paper[source[i]].append((i,j))
  x=avg([means(v)[1]-means(v)[2]for v in paper.values()])
  b=sum(paper.values(),[]);y=means(b)[1]-means(b)[2]
  assert x<0 and y<0
  missing=sorted(set(source[v[0]]for v in active)-set(paper))
  rows.append((m,' '.join(map(str,r)),len(paper),len(b),str(x),str(y),pp(x),pp(y),'|'.join(missing)))
 output('reversals','case dropped papers pairs paper_exact pair_exact papers_pp pairs_pp vanished',rows)
 c=Counter(i for r in lists for i in r)
 output('omission','row occurrences',[(i,c[i])for i in s64])
 print(Counter(r[-1]for r in rows),c)
if __name__=='__main__':witness()
