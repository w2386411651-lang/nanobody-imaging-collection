from conflict import *
cap={k:tuple(sum(G[i]==k and F[i][0]==a for i in U)for a in range(3))for k in range(38)}
def inputs(r):
 with Path("tmp/graph%d.txt"%r).open("w") as f:
  for x in cap.values():print(*x,file=f)
  for g in groups:
   h=Counter(G[i]for i in V[g])
   N=sorted(groups.index(i)for i in (H[g] if r==3 else set(groups)-{g}))
   print(g,len(h),*(a for v in sorted(h.items())for a in v),len(N),*N,file=f)
if __name__=='__main__':inputs(3);inputs(4)
