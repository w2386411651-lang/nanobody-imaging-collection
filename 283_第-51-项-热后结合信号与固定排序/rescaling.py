"""Sensitivity to a constant positive rescaling for each of the four series."""
from orders import *
def by_scale(block,e,origin):
 req={}
 for a,b in itertools.permutations(blue,2):
  vals=[]
  for p,j in block:
   x,z=obtain(p,j,a,e)[5]+e,obtain(p,j,b,e)[4]-e
   def ratio(y):
    assert y>z
    return max(0,F(y-x)/F(y-z))
   if origin is None:
    if x>=z and Y[p]-e<=z:v=0
    else:v=ratio(Y[p]+(e if x<z else -e))
   else:v=ratio(Y[p]+origin[p])
   vals.append(v)
  req[a,b]=max(vals)
 def spread(seq):
  weights={}
  for b in seq:weights[b]=max([1]+[w*req[a,b]for a,w in weights.items()])
  assert min(weights.values())==1
  if origin is not None:
   for p,j in block:
    s=F(Y[p])+origin[p];v=0
    for k in seq:
     a,b=obtain(p,j,k,e)[4:6]
     v=max(v,(s-F(b)-e)*weights[k])
     assert v<=(s-F(a)+e)*weights[k]
  return max(weights.values())
 return (min(spread(perm)for perm in perms),spread(sorted(blue,key=lambda x:em[x])),
         max(spread((b,a))for a,b in pairs[2:4]),
         min(spread(x)for x in perms if all(x.index(a)>x.index(b)for a,b in pairs if em[a]-em[b]>0.2)))
def run():
 stats=[]
 for e in (2,5,10,20):
  for name,sub in names.items():
   lower=by_scale(sub,e,None)
   vals=[by_scale(sub,e,dict(zip('GHI',vec)))for vec in [(e,e,e),(0,0,0)]]
   for i in range(4):
    top=min(x[i]for x in vals)
    assert lower[i]<=top
    stats.append((name,e,('free','fixed','matched','relax_close')[i],float(lower[i]),float(top),int(top==lower[i]),str(lower[i]),str(top)))
 emit('rescaling','selection px criterion necessary feasible equal lower_exact upper_exact',stats)
if __name__=='__main__':run()
