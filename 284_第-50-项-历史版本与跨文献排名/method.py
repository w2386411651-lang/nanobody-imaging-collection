"""Constrained study memberships, aggregated endpoints only."""
from partitions import *
def bounds(fixed,blocks,strict):
 # Within one method the mixed-label case uses the general solver.
 if not strict or len(blocks)==1:
  v=[];attached(fixed,sum(blocks,[]),v)
  return {(k,j):tuple(t*(len(fixed)+k)for t in(p,q))for k,j,p,q in v}
 # All existing hosts for these two label blocks have the same method.
 # Force any one host to accept at most one unknown label.
 def plus(*args):
  r={}
  for tab in args:
   for key,(p,q)in tab.items():
    if key in r:p=min(p,r[key][0]);q=max(q,r[key][1])
    r[key]=(p,q)
  return r
 def tab(g,block):
  if not g:return {(k,0):tuple(v/100 for v in sums_new(block,k))for k in range(1,len(block)+1)}
  return bounds(g,[block],False)
 assert len(blocks)==2
 return plus(*(combine(tab([f for t,f in zip(z,fixed)if t==0],blocks[0]),tab([f for t,f in zip(z,fixed)if t==1],blocks[1]))for z in itertools.product([0,1],repeat=len(fixed))))
def combine(x,y):
 result={}
 for (k,j),(a,b)in x.items():
  for (s,t),(c,d)in y.items():
   tag=k+s,j+t
   p,q=result.get(tag,(a+c,b+d))
   result[tag]=(min(p,a+c),max(q,b+d))
 return result
def run():
 assert all(len({r['method']for r in g})==1 for g in G.values())
 rows=[]
 for a,b in pairs:
  def delta(g):return [difference(x,a,b)for x in g]
  for strict in [False,True]:
   R={(0,0):(F(0),F(0))}
   for method in sorted({x['method']for x in data}):
    fixed=[(len(g),sum(delta(g)))for g in D.values()if g[0]['method']==method]
    blocks=[delta(g)for g in U.values()if g[0]['method']==method]
    base=sum(F(v,100*n)for n,v in fixed)
    R=combine(R,bounds(fixed,blocks,strict)if blocks else {(0,0):(base,base)})
   for (k,j),(p,q)in sorted(R.items()):
    rows.append((a,b,'method_label'if strict else 'method',k,j,p/(len(D)+k),q/(len(D)+k)))
 out('method','left right rule new_groups members_attached low high',rows)
if __name__=='__main__':run()
