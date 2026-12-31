"""Lossless fixed-exponent summary, for unweighted profiled least squares.

Python 3.10+ standard library. Input JSON is [[x,y1,y2,...],...].
Use numbers or decimal / fraction strings. Keep batch IDs aligned by column.
python compact.py build example.json 1 summary.json
python compact.py query summary.json 20
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
import json,sys
def poly(z):
 c=[1]
 for r in z:
  c=[a*r+b for a,b in zip(c+[0],[0]+c)]
 return c
def evaluate(p,t):
 s=0
 for v in reversed(p):s=s*t+F(v)
 return s
def mean(u):return sum(u)/len(u)
def dot(a,b):return sum(v*w for v,w in zip(a,b,strict=True))
def weights(z):
 n=len(z)
 for i,j in combinations(range(n),2):
  a=2*z[i]*z[j]
  yield i,j,[a*q for q in poly(z[k]for k in range(n)if k not in (i,j))]
def build(raw,h=1):
 if type(h)!=int or h<=0:raise ValueError("positive integer exponent required by this exact implementation")
 n=len(raw)
 if n<2:raise ValueError("at least two rows")
 m=len(raw[0])-1
 if m<2 or any(len(row)!=m+1 for row in raw):raise ValueError("matched replicate columns required")
 x=[F(row[0])for row in raw]
 if min(x)<=0 or len(set(x))!=n:raise ValueError("distinct positive x only")
 Y=[list(map(F,row[1:]))for row in raw];z=[v**h for v in x]
 mu=list(map(mean,Y));V=[[v-a for v in row]for row,a in zip(Y,mu)]
 G=[dot(v,v)for v in V];A=[0]*(n-1);B=[0]*(n-1)
 for i,j,w in weights(z):
  gij=dot(V[i],V[j])
  for k,r in enumerate(w):A[k]+=r*gij;B[k]+=r
 return dict(x=x,h=h,m=m,means=mu,sample_variance=[q/(m-1)for q in G],extra=[a/b for a,b in zip(A,B)])
def query(S,K):
 x=list(map(F,S["x"]));m=S["m"];h=S['h'];K=F(K)
 if K<=0:raise ValueError("K must be positive")
 z=[a**h for a in x];t=K**h;g=[r/(r+t)for r in z]
 mu=list(map(F,S["means"]));G=[(m-1)*F(v)for v in S["sample_variance"]]
 C=[v-mean(g)for v in g];a=dot(mu,C)/dot(C,C);b=mean(mu)-a*mean(g)
 rss=m*sum((u-a*r-b)**2 for r,u in zip(g,mu))+sum(G)
 D=poly(z);n=len(x)
 B=[(n-k)*(n-k-1)*v for k,v in enumerate(D[:-2])]
 P=[v*F(r)for v,r in zip(B,S['extra'],strict=True)]
 diag=sum(r*r*v for r,v in zip(g,G));gg=dot(g,g)
 rss2=rss-(diag+evaluate(P,t)/evaluate(D,t))/gg
 return dict(common_rss=rss,individual_rss=rss2,baseline=b,average_amplitude=a)
def read(path):return json.loads(Path(path).read_text(encoding='utf-8-sig'),parse_float=str)
if __name__=='__main__':
 if len(sys.argv)==5 and sys.argv[1]=='build':
  s=build(read(sys.argv[2]),int(sys.argv[3]))
  Path(sys.argv[4]).write_text(json.dumps(s,indent=2,default=str)+'\n',encoding='utf-8')
 elif len(sys.argv)==4 and sys.argv[1]=='query':
  ans=query(read(sys.argv[2]),sys.argv[3])
  print(json.dumps({k:float(v)for k,v in ans.items()},indent=2))
 else:print(__doc__)
