from membership import *
from itertools import combinations
def rotation(mode):
 p={}
 for h,v in cells(mode).items():
  w=sorted(v,key=lambda i:(src[i],i));m=max(Counter(src[i]for i in v).values())
  p.update(zip(w,w[m:]+w[:m]))
 assert sorted(p)==sorted(p.values())
 assert all(key(i,mode)==key(j,mode)for i,j in p.items())
 un=sum(src[i]==src[j]for i,j in p.items())
 assert un==sum(r[5]for r in stats(mode))
 return p
def run():
 A={int(r['row']):int(r['other'])for r in read('mapping')}
 B={int(r['row']):int(r['donor'])for r in read('aggregate_global')}
 for p in [A,B]:
  assert sorted(p)==sorted(p.values())==I and all(src[i]!=src[j]for i,j in p.items())
 assert all(F[i]==F[j] for i,j in A.items())
 assert len({(src[i],src[j])for i,j in A.items()})==405
 assert max(Counter((src[i],src[j])for i,j in B.items()).values())==3
 assert sum(F[i]!=F[j]for i,j in B.items())==371
 assert sum(link[i]!=link[j]for i,j in A.items())==282
 vals=[];loss=0
 for k,v in Q.items():
  x=[A[i]for i in v];y=[B[i]for i in v]
  loss+=int(any(link[i]!=link[A[i]]for i in v))
  for t in range(4):
   for a in range(3):
    def count(u):return sum((F[j][t]if t<3 else link[j])!=a for j in u)
    r,s,q=map(count,(v,x,y));assert r==q and (t==3 or s==r)
    vals.append([k,t+1,a,len(v),r,s,q])
 assert len(vals)==696 and loss==50
 out('margins','paper round fold size original first second',vals)
 res=[]
 for mode in ['old','new','method','stratum','both']:
  p=rotation(mode)
  res.append([mode,len(p),sum(src[i]!=src[j]for i,j in p.items()),len(cells(mode))])
 print(res)
 out('conditions','constraints rows possible signatures',res)
 out('cells','constraint signature n sources largest unavoidable overload_groups',[row for mode in ['old','new','method','stratum','both']for row in stats(mode)])
 print('58 papers × 12 counts verified. Row replacements all outside linked source.')
if __name__=='__main__':run()
