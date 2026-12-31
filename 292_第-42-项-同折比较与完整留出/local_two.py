"""Exact two-column feasibility on a small single stratum by enumerating the first column."""
from common import *
def cuts(k,limit=9):
 V=idx[k];m=len(V);n=max(caps[k]);s=graph(miss);p=[set()for _ in V]
 for u,i in enumerate(V):p[u]={v for v,j in enumerate(V)if j in s[i]}
 order=sorted(range(m),key=lambda i:-len(p[i]));box=[-1]*m;cnt=[0]*3
 outcomes={};ct=Counter();best=limit
 def solve(a):
  nonlocal best
  if a==m:
   x=tuple(sorted(cnt,reverse=True));cap=sorted(caps[k],reverse=True)
   b=sum(max(0,q-w)for q,w in zip(x,cap))
   if b>best//2:return
   ct[b]+=1
   rem=set(range(m));pieces=[]
   while rem:
    g=[min(rem)];rem.discard(g[0])
    for i in g:
     for j in p[i]:
      if j in rem and box[i]!=box[j]:g.append(j);rem.remove(j)
    if len(g)>n+best-b:return
    pieces.append(g)
   pieces.sort(key=len,reverse=True)
   state={(0,0,0):[]}
   for part in pieces:
    new={}
    for sizes,where in state.items():
     for t in D:
      z=list(sizes);z[t]+=len(part)
      if z[t]<=n+best-b:new[tuple(z)]=where+[t]
    state=new
   for sizes,where in state.items():
    y=tuple(sorted(sizes,reverse=True))
    v=sum(max(0,q-w)for q,w in zip(y,cap))
    if b+v>best:continue
    if b+v<best:best=b+v;outcomes.clear()
    if (x,y) not in outcomes:
     code=[None]*m
     for part,c in zip(pieces,where):
      for i in part:code[i]=(box[i],c)
     outcomes[x,y]=dict(zip(V,code))
   return
  i=order[a]
  for t in D:
   if cnt[t]<n+best//2:
    box[i]=t;cnt[t]+=1;solve(a+1);cnt[t]-=1
   if cnt[t]==0:break
 solve(0)
 assert outcomes
 return best,outcomes,dict(ct)
if __name__=='__main__':
 for k in [28,33]:
  best,p,counts=cuts(k)
  print(k,best,len(p),counts,list(p)[:10])
