"""Reference distribution conditional on each stratum-by-fold quota vector."""
from common import *
def compare(tag,n=10000,seed=20261229):
 import numpy as np
 rng=np.random.default_rng(seed)
 w={int(a['row']):list(map(int,list(a.values())[1:]))for a in read(tag)}
 a,b=map(np.array,zip(*miss));no=np.ones(len(miss))
 seen=np.zeros((n,len(miss)),bool);tr=[]
 for t in range(len(w[1])):
  X=np.zeros((n,641),dtype='int8');C={}
  for k,v in idx.items():
   u=[w[i][t]for i in v];C[k]=tuple(u.count(j)for j in D)
   X[:,v]=rng.permuted(np.tile(np.array(u,dtype='int8'),(n,1)),axis=1)
  for e,(i,j) in enumerate(miss):
   g,h=G[i],G[j];s=int(g==h)
   p=sum(x*(y-s)for x,y in zip(C[g],C[h]))/(len(idx[g])*(len(idx[h])-s))
   no[e]*=(1-p)
  seen|=(X[:,a]==X[:,b]);Y=seen.sum(axis=1);tr.append(Y)
  expected=sum(1-no)
  assert abs(Y.mean()-expected)<5*Y.std()/math.sqrt(n)
  yield [tag,t+1,round(expected,6),round(Y.mean(),6),*map(int,np.quantile(Y,[0,.025,.5,.975,1],method='inverted_cdf')),sum(share(w[i][:t+1],w[j][:t+1])for i,j in miss)]
 save('random_'+tag,' '.join('r'+str(i+1)for i in range(len(tr))),zip(*tr))
if __name__=='__main__':
 out=sum([list(compare(tag))for tag in ('fixed','complete','one','two')],[])
 save('random_summary','plan after expectation mean min q025 median q975 max witness',out)
 print(*out,sep='\n')
