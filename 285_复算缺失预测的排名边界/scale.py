"""Reference sets are descriptive finite populations, not draws from a missingness model."""
from audit import *
from math import prod
import check_scale as cc
def v2(t,m):
 return abs(t[m]-t['actual'])
def budget(step):
 # Units: twice the original centidegree. The reference remains fixed for these scenarios.
 return sum(max(0,2*v2(t,'NBsTem')+step)**2 for t in R)-sum(max(0,2*v2(t,'NanoMelt')-step)**2 for t in visible)
def split(k,catalog):
 g=defaultdict(lambda:[0,[]])
 for t in R:
  x=t['actual']
  rank=sum((p['actual']<x)+(p['actual']<=x) for p in R)*k//(2*len(R))
  cell=(rank,int(t['c']) if catalog else -1)
  if t['NanoMelt']is None:g[cell][0]+=1
  else:g[cell][1].append(v2(t,'NanoMelt'))
 return g
def seek(batches,step):
 return sum(sum(max(0,2*v-step)**2 for v in sorted(z)[:n])for n,z in batches)
def run():
 rows=[];cells=[];diag=[]
 threshold=budget(0)//4
 assert threshold==185048
 for k in (1,3,5,10):
  for cat in (0,1):
   g=split(k,cat)
   for (i,c),(n,z)in sorted(g.items()):cells.append((k,cat,i+1,c,n,len(z),int(n<=len(z))))
   groups=list(g.values())
   total=prod(comb(len(z),n)for n,z in groups)
   if total==0:
    rows.append((k,cat,0,'','','','','','insufficient'))
    continue
   best=seek(groups,0)//4
   if best>threshold:below=tied=0
   else:
    q=cc.count([([v*v for v in z],n)for n,z in groups if n],threshold)
    assert q['total']==total
    below,tied=q['strictly_below'],q['equal']
   rows.append((k,cat,total,below,tied,best/10000,sqrt(best/130000),below*1e6/total,'ok'))
   for step in (-2,-1,0,1,2):
    # +/-2 are outer envelopes for simultaneous movements; +/-1 are achievable with the label fixed.
    limit=budget(step);lower=seek(groups,step)
    diag.append((k,cat,step,limit/40000,lower/40000,(limit-lower)/40000))
 out('reference','bins catalog total strict equal min_SSE min_RMSE strict_per_million status',rows)
 out('cells','bins catalog bin group missing available feasible',cells)
 out('precision','bins catalog step budget min_subset_SSE margin',diag)
 print('Computed scale comparisons and precision checks.')
if __name__=='__main__':run()
