"""Three repeats of three balanced folds. Standard library only."""
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
from random import Random
import csv,math
if not __debug__:raise RuntimeError("Enable assertions")
def read(f):
 with open(f+'.csv',encoding='utf-8-sig',newline='')as s:return list(csv.DictReader(s))
def write(f,cols,rows):
 with open(f+'.csv','w',encoding='utf-8-sig',newline='')as s:
  w=csv.writer(s,lineterminator='\n');w.writerow(cols.split());w.writerows(rows)
def choose(n):return n*(n-1)//2
def B(n,k):
 q,r=divmod(n,k);return k*choose(q)+r*q
def limit(n):return 3*B(n,3)-2*B(n,9)
def interval(n):
 q,r=divmod(n,9)
 return 2*q+max(0,(r+2)//3-1),2*q+r//3
def profiles(caps):
 if not caps or any(len(v)!=3 or min(v)<0 or max(v)-min(v)>1 for v in caps):raise ValueError('unbalanced stratum')
 tot=list(map(sum,zip(*caps)));n=sum(tot)
 if max(tot)-min(tot)>1 or n<9:raise ValueError('need balanced total >=9')
 lo,hi=map(list,zip(*(interval(sum(c))for c in caps)))
 a,b=interval(n)
 L=max(a,sum(lo));U=min(b,sum(hi))
 if L>U:return None
 T=lo[:]
 left=L-sum(lo)
 for g in range(len(T)):
  z=min(left,hi[g]-T[g]);T[g]+=z;left-=z
 assert sum(T)==L
 result=[];up=0
 for (x,y,z),v in zip(caps,T,strict=True):
  A=(v+up)//2;B0=v-A
  if v%2:up=1-up
  result.append((x-v,y-v,z-v,A,B0))
 return result
def words(p):
 x,y,z,a,b=p
 assert min(p)>=0
 return [(0,0,0)]*x+[(1,1,1)]*y+[(2,2,2)]*z+[(0,1,2),(1,2,0),(2,0,1)]*a+[(0,2,1),(1,0,2),(2,1,0)]*b
def make(groups,caps,seed=20261229):
 result=profiles(caps)
 if result==None:raise ValueError('simultaneous equality impossible')
 rand=Random(seed);out=[None]*sum(map(len,groups))
 for idx,p in zip(groups,result,strict=True):
  a=words(p);rand.shuffle(a)
  for i,w in zip(idx,a,strict=True):out[i]=w
 assert None not in out
 return out,result
def spectrum(f):
 triples=sum(choose(n)for n in Counter(f).values())
 joints=[sum(choose(n)for n in Counter((v[i],v[j])for v in f).values())for i,j in combinations(range(3),2)]
 meets=sum(sum(choose(n)for n in Counter(col).values())for col in zip(*f))
 doubles=sum(joints)-3*triples
 singles=meets-3*triples-2*doubles
 miss=choose(len(f))-singles-doubles-triples
 return [miss,singles,doubles,triples,*joints]
def load():
 rows=read('source/strata')
 assert [int(x['row'])for x in rows]==list(range(1,len(rows)+1))
 old=[tuple(int(r[s])for s in 'abc')for r in rows]
 strata=[int(r['stratum'])for r in rows]
 groups=[[i for i,v in enumerate(strata)if v==g]for g in sorted(set(strata))]
 caps=[[sum(old[i][0]==t for i in ix)for t in range(3)]for ix in groups]
 return old,strata,groups,caps
def study():
 old,strata,idx,caps=load();new,p=make(idx,caps)
 rows=[]
 for g,ix in [*enumerate(idx),('total',range(len(old)))]:
  f=[old[i]for i in ix];w=[new[i]for i in ix];n=len(ix)
  margins=[tuple(col.count(v)for v in range(3))for col in zip(*f)]
  assert len(set(margins))==1 and margins==[tuple(col.count(v)for v in range(3))for col in zip(*w)]
  s=spectrum(f);t=spectrum(w)
  assert choose(n)-t[0]==limit(n) and t[2]==0
  profile=p[g]if g!='total'else list(map(sum,zip(*p)))
  rows.append([g,n,*margins[0],*interval(n),*profile,*s,*t,choose(n),choose(n)-s[0],limit(n),s[0]-t[0]])
 write('folds','row stratum old1 old2 old3 new1 new2 new3',[[i+1,v,*a,*b]for i,(v,a,b)in enumerate(zip(strata,old,new))])
 write('quota','group n m0 m1 m2 L H d0 d1 d2 A B original0 original1 original2 original3 orig12 orig13 orig23 new0 new1 new2 new3 new12 new13 new23 pairs original optimum gain',rows)
 print('All',rows[-1]);print('strata',list(map(sum,zip(*(r[1:]for r in rows[:-1])))))
if __name__=='__main__':study()
