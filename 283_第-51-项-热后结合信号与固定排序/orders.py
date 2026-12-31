"""Exact feasibility of a shared order, panel readouts in percentage points."""
from common import *
from fractions import Fraction as F
from functools import lru_cache
allpoints=tuple((p,j)for p in panel for j in pos(p))
apparent=frozenset([('G',2),('G',7),('H',1),('I',1)])
names={'all':allpoints,'no_cross':tuple(t for t in allpoints if t not in apparent),
 'keep_G':tuple(t for t in allpoints if t not in {('H',1),('I',1)}),
 'keep_HI':tuple(t for t in allpoints if t not in {('G',2),('G',7)}),
 'clear':tuple((p,j)for p,j in allpoints if all((p,j,s)in double for s in blue))}
names['strict']=tuple(t for t in names['clear']if t not in apparent)
for lab in ('G','H','I','HI'):names[lab]=tuple(t for t in allpoints if t[0]in lab)
perms=tuple(itertools.permutations(blue))
def gain(t,u,v,e):
 p,j=t
 # u is predicted lower and v higher.
 gap=F(obtain(p,j,v,e)[4])-F(obtain(p,j,u,e)[5])-2*e
 return gap*K[p]/(F(Y[p])-3617+2*e)
def cover(allowed,n):
 v=set(allowed)
 if (1<<n)-1 in v:return 1
 v=[x for x in v if not any(x!=y and x&y==x for y in v)]
 @lru_cache(None)
 def rec(todo):
  if not todo:return 0
  pivot=todo&-todo
  return 1+min(rec(todo&~z)for z in v if z&pivot)
 return rec((1<<n)-1)
def precalc(e):
 return {t:{(a,b):gain(t,a,b,e)for a,b in itertools.permutations(blue,2)}for t in allpoints}
def conflict(C,block,mode='all'):
 edges={frozenset((a,b))for a,b in {'all':pairs,'within':pairs[:2],'matched':pairs[2:4]}[mode]}
 def cell(t,order):
  return max([F(0)]+[C[t][a,b]for a,b in combinations(order,2)if frozenset((a,b))in edges])/2
 return [[cell(t,order)for t in block]for order in perms]
def witness(t,order,e,eps):
 p,j=t;scale=F(K[p])/(F(Y[p])-3617+2*e)
 y0=F(Y[p])+e
 z=None
 for u in order:
  a,b=obtain(p,j,u,e)[4:6]
  lo=(y0-F(b)-e)*scale;hi=(y0-F(a)+e)*scale
  z=lo-eps if z is None else max(z,lo-eps)
  assert z<=hi+eps
def run():
 results=[];tails=[];curves=[];deletes=[];pairvals=[];epsilon=[]
 for e in (2,5,10,20):
  C=precalc(e)
  for name,block in names.items():
   for mode in ['all','within','matched']:
    errors=conflict(C,block,mode)
    fixed=perms.index(tuple(sorted(blue,key=lambda k:em[k])))
    worst=[max(v)for v in errors]
    fit=[sum((1<<j)for j,d in enumerate(row)if not d)for row in errors]
    cap=min(worst);z=worst.index(cap)
    if mode=='all':
     for t in block:witness(t,perms[z],e,cap)
    minomit=len(block)-max(f.bit_count()for f in fit)
    mincov=cover(fit,len(block))
    switch=0;gaps=[]
    for a,b in pairs:
     if mode=='within' and (a,b)not in pairs[:2]or mode=='matched'and(a,b)not in pairs[2:4]:continue
     x=max(C[t][a,b]for t in block);y=max(C[t][b,a]for t in block)
     both=max(0,min(x,y))/2;switch+=both>0;gaps.append(both)
     if mode=='all':pairvals.append((name,e,a,b,float(max(0,x)),float(max(0,y)),float(both)))
    results.append((name,e,mode,len(block),switch,float(worst[fixed]),float(cap),str(cap),float(max(gaps)),worst.count(cap),minomit,mincov))
    if mode!='all':continue
    for j,(p,k)in enumerate(block):
     sub=[max(t[:j]+t[j+1:]) for t in errors]
     deletes.append((name,e,p,k,float(min(sub)),float(sub[fixed])))
    for m in range(len(block)):
     vals=[sorted(v,reverse=True)[m]for v in errors]
     tails.append((name,e,m,float(min(vals)),float(vals[fixed])))
    for tol in (0,1,2,3,5,10):
     bits=[sum(1<<j for j,d in enumerate(row)if d<=tol)for row in errors]
     epsilon.append((name,e,tol,len(block)-max(f.bit_count()for f in bits),cover(bits,len(block))))
    if e==2:
     for r,(w,m)in enumerate(sorted((w,len(block)-f.bit_count())for w,f in zip(worst,fit)),1):
      curves.append((name,r,float(w),m))
 emit('orders_all','selection px scope n flipped_pairs fixed_lower free_lower free_fraction pair_lower opt_count omit cover',results)
 emit('pair_proof','selection px left right left_larger right_larger either_error',pairvals)
 emit('ranked_errors','selection place max_error omit',curves)
 emit('omit','selection px omitted best_order fixed_order',tails)
 emit('exclude_one','selection px removed_panel pos best_order fixed_order',deletes)
 emit('allowance','selection px extra_error omit cover',epsilon)
if __name__=='__main__':run()
