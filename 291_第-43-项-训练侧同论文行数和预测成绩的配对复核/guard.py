"""Guards to exclude matching paper totals in a three-round extension."""
from graph import *
def rules(Z):
 masks=defaultdict(list)
 for k,v in Q.items():
  g=src[min(v)];c=Z[g]
  if len(v)==1:continue
  p=[i for i in I if src[i]!=g and Z[src[i]]==c]
  gaps=[(sum(F[j][t]==a for j in v)-sum(F[i][t]==a for i in p),t,a)for t in range(3)for a in range(3)]
  n,t,a=max(gaps)
  if n>0:masks[c].append((t,a))
  else:masks[c].append([{F[j][t]for j in v}for t in range(3)])
 return masks
def allowed(p,mask):
 for m in mask:
  if type(m)==tuple:
   if p[m[0]]==m[1]:return False
  elif all(x in y for x,y in zip(p,m)):return False
 return True
