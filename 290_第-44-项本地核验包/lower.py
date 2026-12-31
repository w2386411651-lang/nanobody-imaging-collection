from groups import *
def hist(m):
 return {k:Counter(G[i]for i in v)for k,v in components(m).items()}
def losses(m):
 z=hist(m);answer=[]
 for g in H:
  S={(0,0,0)}
  for v in z.values():
   n=v[g]
   if n:S={(a+n,b,c)for a,b,c in S}|{(a,b+n,c)for a,b,c in S}|{(a,b,c+n)for a,b,c in S}
  answer.append(min(sum(max(0,x[f]-Q[g,f])for f in T)for x in S))
 return answer
