"""Construct extra folds by swapping within strata. Any proved minimum comes from bounds and a separate census."""
from common import *
def find(R,seed,limit=10000):
 rng=random.Random(seed)
 W=[[0]*R for i in range(641)]
 for k,v in idx.items():
  for c in range(R):
   a=[orig[i][0]for i in v];rng.shuffle(a)
   for i,n in zip(v,a):W[i][c]=n
 nbr=graph(need)
 def fail(i,j):
  x,y=W[i],W[j]
  return x[0]!=y[0]and x[1]!=y[1]and x[2]!=y[2]and(R==3 or x[3]!=y[3])
 bad={(i,j)for i,j in need if fail(i,j)}
 tab={};best=len(bad);last=0
 for step in range(limit):
  if not bad:break
  a,b=rng.choice(sorted(bad));move=[]
  for i,j in ((a,b),(b,a)):
   for c in range(R):
    to=W[j][c];fr=W[i][c]
    if sum(q==to for q in (W[k][c]for k in idx[G[i]]))==0:continue
    W[i][c]=to
    ai=sum(fail(i,u)for u in nbr[i])
    W[i][c]=fr
    bi=sum(fail(i,u)for u in nbr[i])
    for h in idx[G[i]]:
     if W[h][c]!=to or h==j:continue
     before=sum(fail(h,u)for u in nbr[h])
     W[h][c]=fr
     after=sum(fail(h,u)for u in nbr[h])
     W[h][c]=to
     linked=(h in nbr[i]and fail(i,h))
     loss=ai-bi+after-before+2*linked
     score=loss+(int(tab.get((i,c),-1)>step)+int(tab.get((h,c),-1)>step))*int(loss>=0)*2
     move.append((score,rng.random(),i,h,c))
  if not move or step-last>200 or rng.random()<.05:
   i=rng.choice([a,b]);c=rng.randrange(R);h=rng.choice(idx[G[i]])
   if step-last>200:last=step
  else:_,_,i,h,c=min(move)
  W[i][c],W[h][c]=W[h][c],W[i][c]
  tab[i,c]=tab[h,c]=step+6
  for u in (i,h):
   for j in nbr[u]:
    edge=(min(u,j),max(u,j))
    if fail(u,j):bad.add(edge)
    else:bad.discard(edge)
  if len(bad)<best:best=len(bad);last=step
 assert bad=={(i,j)for i,j in need if fail(i,j)}
 return W,step,best,sorted(bad)
if __name__=='__main__':
 for seed in range(20261229,20261235):
  w,i,b,v=find(3,seed)
  print(seed,i,b,len(v),v[:5],flush=True)
  if not v:
   save('strict','row s1 s2 s3',[[i,*w[i]]for i in rows]);break
