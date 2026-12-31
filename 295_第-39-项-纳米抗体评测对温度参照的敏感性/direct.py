"""Verify all reported sensitivity examples directly from the anonymous constants."""
from scores import *
from collections import Counter
def read(p):
 with open(p+'.csv',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def main():
 checks=[]
 for K in [47,53]:
  base=score(Y)[:56].mean(1);costs={(r['metric'],r['A'],r['B']):r for r in read('cost'+str(K))}
  # Vectorized rank evaluation: precompute standardized ranks of each frozen column.
  X=[unit(rankdata(P[:56,s,j],axis=1))for s,j in bins]
  masks={}
  def rec(mask):
   if mask in masks:return masks[mask]
   y=Y.copy()
   for u in range(K):
    if (mask>>u)&1:y[I[u]]=T[u]
   a=np.mean([w@unit(rankdata(y[j]))for w,(s,j)in zip(X,bins)],0)
   b=np.mean([abs(P[:56,s,j]-y[j]).mean(1)for s,j in bins],0)
   masks[mask]=[a,b]
   return masks[mask]
  for v in read('limits'+str(K)):
   i,j=int(v['i']),int(v['j']);m=0 if v['metric']=='rho'else 1;u=int(v['scale']);error=int(v['error'])/u
   key=v['metric'],v['A'],v['B']
   def gap(t):return rec(t)[m][i]-rec(t)[m][j]
   for col,mask in [('start',0),('end',(1<<K)-1)]:
    assert abs(gap(mask)-int(v[col])/u)<=error+3e-13
    assert abs(int(v[col]))>int(v['error'])
   if v['status']=='both':
    c=costs[key];mask=int(c['example']);assert mask.bit_count()==int(c['lower'])==int(c['upper'])
    assert gap(0)*gap(mask)<0
    for a,b in [('approx_min','mask_min'),('approx_max','mask_max')]:
     assert abs(gap(int(v[b]))-int(v[a])/u)<=error+3e-13
    checks.append([K,*key,c['lower'],gap(0),gap((1<<K)-1),gap(mask),gap(int(v['mask_min'])),gap(int(v['mask_max']))])
  for j in range(K):rec(1<<j)
  ii,jj=np.triu_indices(56,k=1)
  for m,k in enumerate(['rho','mae']):
   dx=base[ii,m]-base[jj,m]
   def flips(q):return np.sum(dx*(q[ii]-q[jj])<0)
   print(K,k,'example max (lower bound)',max(flips(t[m])for t in masks.values()),'over',len(masks),'tables')
   any1=set()
   for j in range(K):
    z=rec(1<<j)[m]
    any1.update((N[a],N[b])for a,b in zip(ii,jj)if (base[a,m]-base[b,m])*(z[a]-z[b])<0)
   assert any1=={(r['A'],r['B'])for r in costs.values()if r['metric']==k and int(r['upper'])==1}
 output('examples','K metric A B minimum_switches original alternate minimal_example low_example high_example',checks)
 print('Checked',len(checks),'flip witnesses and minima of size one')
if __name__=='__main__':main()
