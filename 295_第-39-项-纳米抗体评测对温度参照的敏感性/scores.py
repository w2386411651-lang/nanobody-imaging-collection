"""Statistics only. Every model faces the same reference vector."""
import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
import csv,sys,json,hashlib,gzip,itertools
from pathlib import Path
if Path('../../.research-deps/scipy').exists():sys.path.insert(0,'../../.research-deps')
import numpy as np
from scipy.stats import rankdata
src=Path('source/numbers.json.gz')
assert hashlib.sha256(src.read_bytes()).hexdigest()=='e58f51bcadfa46733c1c5c7db07cfc12afc076317cd945494880bf872719ed1c'
D=json.loads(gzip.decompress(src.read_bytes()))
P,F,Y,T,I,R=[np.array(D[k])for k in ['P','F','Y','T','ix','ref']]
N=D['names'];ix=np.arange(640);bins=[(s,np.where(F[s]==k)[0])for s in range(3)for k in range(3)]
def lab(n):
 y=Y.copy();y[I[:n]]=T[:n];return y
def unit(x):
 z=x-x.mean(-1,keepdims=True)
 return z/np.sqrt((z*z).sum(-1,keepdims=True))
def met(p,y):
 return np.column_stack([unit(rankdata(p,axis=1))@unit(rankdata(y)),abs(p-y).mean(-1),unit(p)@unit(y),p.std(-1)/y.std()])
def score(y,g=bins):return np.stack([met(P[:,s,j],y[j])for s,j in g],1)
def pool(n=640):return [(s,I[:n]if n<640 else ix)for s in range(3)]
def output(name,cols,rows):
 with open(name+'.csv','w',encoding='utf-8-sig',newline='') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(cols.split());w.writerows(rows)
def arch(z):
 z=np.array([float(format(t,'.3g'))for t in z.ravel()]).reshape(z.shape)
 return np.c_[z.mean(1),z.std(1)]
if __name__=='__main__':
 from audit import archive
 archive(score(Y),score(Y,pool()))
