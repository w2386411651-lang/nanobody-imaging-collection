"""Blind randomisation with fixed margins. Seeded Monte Carlo and exact expectations."""
from protect import *
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
def run():
 old,s,idx,caps=load();blind=make(idx,caps)[0]
 D=papers()
 pair=[(i,j)for _,v in D for i,j in combinations(v,2)]
 i,j=np.array(pair).T;lengths=np.array([choose(len(a))for _,a in D])
 starts=np.cumsum([0]+list(lengths[:-1]))
 count=[Counter(blind[i]for i in g)for g in idx]
 @lru_cache(None)
 def expected(g,k,prop):
  den=len(idx[g])*(len(idx[k])-(g==k))
  if not prop:
   no=Q(den-sum(x*(y-(g==k))for x,y in zip(caps[g],caps[k])),den)
   return 1-no**3
  return Q(sum(c*(d-(g==k and x==y)) for x,c in count[g].items()for y,d in count[k].items()if any(a==b for a,b in zip(x,y))),den)
 out=[]
 for prop in [False,True]:
  e=[sum((expected(s[i],s[j],prop)for i,j in combinations(a,2)),Q(0))for _,a in D]
  alln=sum(expected(g,k,prop)*(choose(len(a))if g==k else len(a)*len(b))for g,a in enumerate(idx)for k,b in enumerate(idx)if k>=g and (g!=k or len(a)>1))
  st=sum(expected(g,g,prop)*choose(len(a))for g,a in enumerate(idx)if len(a)>1)
  if prop:assert alln==limit(640)and st==sum(limit(len(a))for a in idx)
  theory=[float(alln),float(st),float(sum(e)),float(sum(w/int(c)for w,c in zip(e,lengths))/len(e)),None]
  name='codes'if prop else 'independent'
  rng=np.random.default_rng(20261229+int(prop));result=[]
  batch=250
  def bins(array,w):
   freq=np.bincount((array+np.arange(batch)[:,None]*w).ravel(),minlength=batch*w).reshape(batch,w)
   return ((freq*(freq-1))//2).sum(1)
  shifts=np.array(s)[None,:]*27
  for rep in range(40):
   F=np.empty((batch,640,3),dtype=np.int32)
   for ix in idx:
    t=np.array([blind[a]for a in ix]);l=len(ix)
    if prop:F[:,ix]=t[rng.random((batch,l)).argsort(axis=1)]
    else:F[:,ix]=np.take_along_axis(t[None,:,:],rng.random((batch,l,3)).argsort(axis=1),axis=1)
   a,b,c=F.transpose(2,0,1)
   vals=[]
   for local in [False,True]:
    off=shifts if local else 0
    w=27*(len(idx)if local else 1)
    J=sum(bins(x*3+y+off,w) for x,y in [(a,b),(a,c),(b,c)])
    u=bins(a*9+b*3+c+off,w)
    vals.append(3*(sum(B(len(z),3)for z in idx)if local else B(640,3))-J+u)
   good=(F[:,i]==F[:,j]).any(2)
   total=np.add.reduceat(good,starts,axis=1)
   vals.extend([total.sum(1),(total/lengths).mean(1),(total==0).sum(1)])
   result.append(np.array(vals).T)
  result=np.concatenate(result)
  for v,k,t in zip(result.T,['all','strata','paper_pairs','paper_macro','paper_zero'],theory):
   if t is not None:assert abs(v.mean()-t)<.00000001+6*v.std()/100
   print(name,k,t,np.round([v.mean(),*np.quantile(v,[.025,.975])],6))
   out.append([name,k,t,len(v),v.mean(),v.std(ddof=1),*np.quantile(v,[.025,.975]),v.min(),v.max()])
 write('randomisation','scheme estimand expectation draws mean sd p025 p975 min max',out)
if __name__=='__main__':run()
