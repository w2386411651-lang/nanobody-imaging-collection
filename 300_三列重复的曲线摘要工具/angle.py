"""Offline three-column reader. After export, query/solve need only the summary.
Rows: JSON array [[positive x, y1, y2, y3], ...], strictly increasing x.
Use decimal or rational strings. Run without -O. Fixed Hill range [1,2] in solve.
"""
from globalfit import *
from restore import read
from pathlib import Path
import json
def check(x,b):
 if not isinstance(b,int)or not 2<=b<=24:raise ValueError('2 to 24 bits')
 if len(x)<3 or min(x)<=0 or any(a>=b for a,b in zip(x,x[1:])):raise ValueError('at least three increasing positive x')
def load_record(q):
 b=q['bits'];x=list(map(F,q['x']));check(x,b)
 mu=list(map(F,q['mean']));var=list(map(F,q['sample_var']))
 if len(mu)!=len(x) or len(var)!=len(x)or min(var)<0:raise ValueError('malformed summary')
 if len(q['codes'])!=max(0,sum(v>0 for v in var)-1)or any(not isinstance(j,int)or j<0 or j>=1<<b for j in q['codes']):raise ValueError('incorrect code')
 # Only x and row means go into this carrier. Supply contrasts and total scatter separately.
 return [[u,m,m,m]for u,m in zip(x,mu)],sum(2*v for v in var)
def profile(q,uncertain):
 rows,t=load_record(q)
 m=Profile(rows,decode(q,uncertain));m.T=f(t)
 return m
def query(q,K,h):
 if min(K,h)<=0:raise ValueError('K,h must be positive')
 m=profile(q,False)
 p=(f(K)/m.top).log()
 rss=m.T+m.M-m.at(p,h)
 err=m.T*(A.pi()/2**q['bits']).sin()
 return dict(center_sse=str(rss),error_upper_ball=str(err),outer_sse=str(rss+A(0,err.upper())))
def bound(q):
 from seeds import np,seed
 rows,t=load_record(q)
 x=np.array([float(a[0])for a in rows]);mu=np.array([float(a[1])for a in rows])
 v=np.array([complex(z)for z in decode(q,False)])
 if not t and all(a[1]==rows[0][1]for a in rows):return dict(K=[0,None],h=[1,2],positive=False,constant=True)
 p=seed(x,mu,(v[:,None]*v.conj()).real)
 return solve(profile(q,True),p,tol=5e-5,maxnodes=50000)
if __name__=='__main__':
 if not __debug__:raise RuntimeError('enable checks')
 cmd=sys.argv[1];src=read(sys.argv[2])
 if cmd=='encode':
  rows=[list(map(F,a))for a in src];b=int(sys.argv[3]);check([r[0]for r in rows],b)
  if not all(len(a)==4 for a in rows):raise ValueError('three readings per row')
  q=encode(rows,b)
  with open(sys.argv[4],'x',encoding='utf-8',newline='\n')as w:w.write(json.dumps(q,indent=1,default=str)+'\n')
 elif cmd=='query':print(json.dumps(query(src,F(sys.argv[3]),F(sys.argv[4])),indent=1))
 elif cmd=='solve':print(json.dumps(bound(src),indent=1))
 else:raise ValueError('encode rows.json bits newfile.json | query record.json K h | solve record.json')
