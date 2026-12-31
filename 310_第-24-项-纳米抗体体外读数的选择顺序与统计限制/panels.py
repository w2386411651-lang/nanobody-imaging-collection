"""Exact scan for arbitrary rational rows and sign patterns. Scores in milli-units."""
from fractions import Fraction as F
from math import lcm,comb,factorial
from itertools import product,permutations
from pathlib import Path
from collections import Counter
import json
from scores import dump,Scan,source

def positive(a,b,c,strict):
 if strict:return a>0 or c>0 or (b>0 and b*b>4*a*c)
 return a>=0 or c>=0 or (b>0 and b*b>=4*a*c)

def interval(scan,low,high,upper=False):
 # Apply a separate worst endpoint to each contrast. The resulting lower bound
 # need not be attainable simultaneously across contrasts.
 if upper:low,high=high,low
 L=lcm(*(q.denominator for q in low+high))
 x=[-1000*int(q*L) for q in low]
 y=[-1000*int(q*L) for q in high]
 best=0;strict=False;idx=None
 for ids,a,b,c,*_ in scan.quads:
  i,j,k,h=ids
  vec=x[i],y[j],x[k],y[h]
  num=[sum(u*v for u,v in zip(vec,z)) for z in (a,b,c)]
  den=[L*sum(map(abs,z)) for z in (a,b,c)]
  strict |= positive(*num,True)
  lo=best;hi=1+max(t//s for t,s in zip(num,den))
  while hi>lo+1:
   q=(lo+hi)//2
   if positive(*(t-q*s for t,s in zip(num,den)),False):lo=q
   else:hi=q
  if lo>best:best=lo;idx=ids
 assert not best or strict
 return best,strict,idx

def compute(rows,key):
 n=len(rows[0][2]);scan=Scan([F(r[0]) for r in rows])
 mat=[[F(t)for t in r[2]]for r in rows]
 signs=list(product([1,-1],repeat=n))
 def scores(M):
  tab=[]
  for s in signs:
   means=[sum(t*a for a,t in zip(s,r))/n for r in M]
   tab.append(interval(scan,means,means)[0])
  return tab
 def count(tab):return sum(t>=tab[0]for t in tab)
 m=[sum(r)/len(r) for r in mat]
 main=interval(scan,m,m)
 ex=interval(scan,list(map(min,mat)),list(map(max,mat)))
 out=dict(rows=len(rows),n=n,score=main[0],strict_mean=main[1],range_score=ex[0],strict_range=ex[1],
   support=[rows[i][1]for i in main[2]]if main[2] else [])
 if key=='E1_missing_F8':
  out['n']=[len(r)for r in mat]
  return out
 assert all(len(r)==n for r in mat)
 tab=scores(mat)
 assert main[0]==tab[0]
 bounds=[];num=0;cap=0
 for k in range(n+1):
  pairs=[[(sum(r)-2*sum(sorted(r,reverse=rev)[:k]))/n for r in mat]for rev in (True,False)]
  lo=interval(scan,*pairs)[0];hi=interval(scan,*pairs,upper=True)[0]
  assert all(lo<=q<=hi for q,s in zip(tab,signs)if s.count(-1)==k)
  bounds.append([lo,hi])
  if lo>=tab[0]:num+=comb(n,k)
  if hi>=tab[0]:cap+=comb(n,k)
 out.update(signed=tab,count=count(tab),bounds=bounds,guaranteed=[num,cap])
 if key.startswith('C'):
  hist=Counter()
  for tail in product(*(permutations(r)for r in mat[1:])):
   trial=scores([mat[0],*tail])
   assert trial[0]==tab[0]
   hist[count(trial)]+=1
  assert num<=min(hist)<=max(hist)<=cap and sum(hist.values())==factorial(n)**(len(rows)-1)
  out['all']=dict(sorted(hist.items()))
 return out

if __name__=='__main__':
 data=json.loads(Path('source/extra.json').read_bytes())
 data['E1_drop_F8_row']=[r for r in data['E1']if r[1]!=8]
 data['E1_drop_F']=[[x,h,row[:-1]]for x,h,row in data['E1']]
 data['E1_missing_F8']=[[x,h,row[:-1]if h==8 else row]for x,h,row in data['E1']]
 out={k:compute(v,k)for k,v in {**source(),**data}.items()}
 for k,t in out.items():print(k,t['score'],t['strict_mean'],t['range_score'],t['strict_range'],t.get('count'),t.get('guaranteed'),t.get('all'),t.get('bounds'))
 for k in ('G1','G2'):
  assert [out[k]['signed'][i] for i in [0,7,4,2,1,3,5,6]]==json.loads(Path('aligned.json').read_bytes())[k]['as_is']
 dump('panels.json',out)
