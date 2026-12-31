"""Exact synthetic sign orbits. Real input is only for a threefold copy control."""
from panels import *
from functools import lru_cache
def experiment(x,centers,errors):
 scan=Scan(x)
 @lru_cache(None)
 def T(m):return interval(scan,list(m),list(m))[0]
 n=len(centers);order=list(product([1,-1],repeat=n))
 def transformed(e,s,true):
  return tuple(sum(((1 if true else sj)*c+sj*ej*y for ej,sj,c,y in zip(e,s,col,err)),F(0))/n
      for col,err in zip(zip(*centers),zip(*errors)))
 out=[]
 for e in order:
  actual=[T(transformed(e,s,True))for s in order]
  raw=[T(transformed(e,s,False))for s in order]
  assert actual[0]==raw[0] and all(i<=j for i,j in zip(actual,raw))
  out.append(dict(score=raw[0],raw=sum(v>=raw[0]for v in raw),oracle=sum(v>=actual[0]for v in actual)))
 for k in range(len(order)+1):
  assert sum(t['raw']<=k for t in out)<=sum(t['oracle']<=k for t in out)<=k
 return out
def main():
 x=list(map(F,[0,1,2,4,8]));z=[[F(0)]*len(x)for _ in range(3)]
 f=[[i+q*(10+i)/(q+i+1)for q in x]for i in range(3)]
 d=[[F(v)for v in row]for row in [[1,4,-2,0,-1],[0,3,-2,-2,2],[-2,1,3,-1,2]]]
 a=experiment(x,z,z);b=experiment(x,z,d);c=experiment(x,f,d)
 assert all(t['score']==0 and t['raw']==8 for t in a)
 assert all(t['raw']==t['oracle']for t in b)
 assert any(t['raw']>t['oracle']for t in c)
 scan=Scan([F(q)for q,_,_ in source()['G1']])
 m=[sum(map(F,row))/3 for q,h,row in source()['G1']]
 tab=[]
 for s in product([1,-1],repeat=3):
  v=[sum(s)*q/3 for q in m]
  tab.append(interval(scan,v,v)[0])
 assert tab[0]>0 and sum(t>=tab[0]for t in tab)==5
 dump('controls.json',dict(ties=a,zero=b,nonzero=c,duplicated_G1_scores=tab))
 print('nonzero center',c,'duplicated',tab)
if __name__=='__main__':main()
