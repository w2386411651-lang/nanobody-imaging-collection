"""Offline evidence checks. Positive intervals, all threshold comparisons are inclusive."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from math import sqrt
import csv,json
def data(stem):
 with open(stem+'.csv',encoding='utf8') as f:return list(csv.DictReader(f))
def save(name,value):
 Path(name+'.json').write_bytes((json.dumps(value,indent=2,ensure_ascii=False,default=float)+'\n').encode())
def half(v):return F(1,2*10**len(v.partition('.')[2]))
def box(x,scale=1):
 return ((F(x)-half(x))/scale,(F(x)+half(x))/scale)
def div(a,b):return a[0]/b[1],a[1]/b[0]
def profile(d,k=2):
 # log-scale interval of a common ratio, allowing the smallest possible subset removal
 out={}
 for pct in (0,1,2,5,10,20):
  f=(1+F(pct,100))**k
  low=max(x[0] for x in d.values())/f; high=min(x[1] for x in d.values())*f
  keep=max(([i for i,(l,h) in d.items()if l/f<=a/f<=h*f]for a,b in d.values()),key=len)
  out[pct]=dict(remove=len(d)-len(keep),kept=keep,lower=low,upper=high)
 return out
def ratio(d,k=2):
 # input ratio combines k individual intervals, each can be multiplied/divided by s
 a=max(d,key=lambda i:d[i][0]); b=min(d,key=lambda i:d[i][1])
 lo,hi=d[a][0],d[b][1]
 return dict(max_lower=lo,min_upper=hi,rows=[a,b],gap=lo/hi,
             scale=max(1,float(lo/hi)**(1/(2*k))),fixed_one=max(1,float(lo)**(1/k),float(1/hi)**(1/k)))
def order(d):
 # i must precede j when at least one lower(j)/upper(i) exceeds s^2
 w={(i,j):max(b[0]/a[1]for a,b in zip(d[i],d[j]))for i in d for j in d}
 paths=w.copy()
 for k in d:
  for i in d:
   for j in d: paths[i,j]=max(paths[i,j],min(paths[i,k],paths[k,j]))
 t=max(1,max(paths[i,i]for i in d))
 rev=[(i,j) for i,j in combinations(d,2) if min(w[i,j],w[j,i])>1]
 def sort(keys,g):
  todo=list(keys);seq=[]
  while todo:
   a=next((i for i in todo if all(w[j,i]<=g for j in todo)),None)
   if a is None:return None
   seq.append(a);todo.remove(a)
  return seq
 def witness(seq,g):
  m=[0]*len(d[seq[0]]); out={}
  for i in seq:
   m=[max(a,b[0])for a,b in zip(m,d[i])]
   assert all(a<=b[1]*g for a,b in zip(m,d[i]))
   out[i]=[float(a)/sqrt(g)for a in m]
  return out
 def trim(s2):
  for n in range(len(d),0,-1):
   for keys in combinations(d,n):
    seq=sort(keys,s2)
    if seq:return dict(remove=len(d)-n,kept_in_order=seq)
 return dict(scale=sqrt(t),opposites=rev,n_opposites=len(rev),witness=witness(sort(d,t),t),
             trim={p:trim((1+F(p,100))**2)for p in (0,1,2,5,10,20)})
def study(d):
 u={i:div(b,a)for i,(a,b)in d.items()}
 val=ratio(u); o=order(d)
 drop={i:ratio({j:u[j]for j in d if j!=i})['scale']for i in d}
 oo={i:order_simple({j:d[j]for j in d if j!=i})for i in d}
 return dict(ratio=val,allowed=u,order=o,loo=drop,loo_order=oo,proportional=profile(u),
             both_pass={p:[val['scale']<=1+p/100,o['scale']<=1+p/100]for p in (0,1,2,5,10,20)})
def order_simple(d):
 # for two endpoints, a directed cycle implies a pair in opposite order
 assert len(next(iter(d.values())))==2
 return sqrt(max([1]+[min(d[j][0][0]/d[i][0][1],d[i][1][0]/d[j][1][1])for i in d for j in d]))
def dual():
 allrows=data('dual'); out={}
 for t in ('2','6'):
  sc=1 if t=='2'else 100
  d={int(r['id']):(box(r['R'+t],sc),box(r['H'+t],sc))for r in allrows}
  assert all(abs(study0-order_simple(d))<1e-10 for study0 in [order(d)['scale']])
  sec={int(r['id']):tuple(min(1,x)for x in box(r['SEC'+t],100))for r in allrows}
  for label,exclude in [('all',()),('no8',(8,)),('no38',(3,8))]+[('block'+str(k+1),set(d)-set(range(1+k*3,4+k*3)))for k in range(4)]:
   z={i:x for i,x in d.items()if i not in exclude}
   out[t+'_'+label]=r=study(z)
   r['triple']=order({i:(*z[i],sec[i])for i in z})
   r['SEC_R']=study({i:(sec[i],z[i][0])for i in z})['ratio']
   r['SEC_H']=study({i:(sec[i],z[i][1])for i in z})['ratio']
   assert abs(r['order']['scale']-order_simple(z))<1e-10
 out['sum3']={int(r['id']):sum(F(r[k])for k in 'pre SEC6 post1 post2 post3'.split())for r in allrows}
 u={i:div(q,out['2_all']['allowed'][i])for i,q in out['6_all']['allowed'].items()}
 out['interaction']={'intervals':u,'all':ratio(u,4),'profile':profile(u,4),'no38':ratio({i:v for i,v in u.items()if i not in (3,8)},4),
  'loo':{j:ratio({i:v for i,v in u.items()if i!=j},4)['scale']for j in u}}
 return out
def methods():
 rows=data('method')
 def limits(r,k):return box(r[k+'L'])[0],box(r[k+'U'])[1]
 labels=[(int(r['id']),r) for r in rows if r['R23']]
 return {'functional':study({i:(limits(r,'R'),limits(r,'H'))for i,r in labels}),
 'cross_H':study({i:(box(r['H24'],100),limits(r,'H'))for i,r in labels}),
 'charge_H':study({int(r['id']):(box(r['I22'],100),box(r['H24'],100)) for r in rows})}
if __name__=='__main__':
 save('paired',dual());save('references',methods())
