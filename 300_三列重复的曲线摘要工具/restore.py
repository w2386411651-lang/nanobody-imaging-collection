"""Exact three-column supplement, standard-library-only.
All decimals are read from strings. Standard basis uses compressed output from compact.py.
"""
from fractions import Fraction as F
from compact import dot,poly,evaluate,build
from itertools import combinations
from math import gcd,lcm
from functools import reduce
from pathlib import Path
import sys,json
def mul(a,b):
 p=[F(0)]*(len(a)+len(b)-1)
 for i,u in enumerate(a):
  for j,v in enumerate(b):p[i+j]+=u*v
 return p
def times(a,x):return [v*x for v in a]
def add(*p):return [sum(v)for v in zip(*p,strict=True)]
def trim(p):
 while p and p[-1]==0:p.pop()
 return p
def derivative(p):return [v*i for i,v in enumerate(p)if i]
def basis(z):
 return [times(poly(z[:i]+z[i+1:]),v)for i,v in enumerate(z)]
def modulus(s):
 if s['m']!=3:raise ValueError('This implementation is for three replicates.')
 z=[F(x)**s['h']for x in s['x']];n=len(z)
 w=poly(z);P=basis(z)
 c=[(n-i)*(n-i-1)*v*F(u)for i,(v,u)in enumerate(zip(w[:-2],s['extra'],strict=True))]
 T=add(mul(w,c),*[times(mul(p,p),2*F(a))for p,a in zip(P,s['sample_variance'],strict=True)])
 return z,P,T
def samplegram(R):
 e=[[v-sum(row)/len(row)for v in row]for _,*row in R]
 return [[dot(a,b)for b in e]for a in e]
def supplement(R,h=1):
 R=[list(map(F,u))for u in R]
 s=build(R,h);G=samplegram(R);n=len(G)
 if s['m']!=3:raise ValueError('need triples')
 # The anchor and omitted row are deterministic from the public variances and order.
 a=max(range(n),key=lambda i:G[i][i])
 b=next(i for i in reversed(range(n))if i!=a)
 return dict(summary=s,anchor=a,omitted=b,links=[G[a][j]for j in range(n)if j not in (a,b)]if G[a][a]else[])
def recover(record):
 s=record['summary'];a=record['anchor'];b=record['omitted']
 z,P,T=modulus(s);n=len(z)
 d=2*F(s['sample_variance'][a])
 if not d:
  if any(map(F,s['sample_variance'])):raise ValueError('invalid zero anchor')
  return [[F(0)]*n for i in range(n)]
 c=[evaluate(p,-v)for p,v in zip(P,z)]
 idx=[i for i in range(n)if i not in (a,b)]
 links=dict(zip(idx,map(F,record['links']),strict=True));links[a]=d
 # U=sum_i G_ai P_i. U'(-z_a)=T'(-z_a)/(2*c_a).
 v=[evaluate(derivative(p),-z[a])for p in P]
 links[b]=(evaluate(derivative(T),-z[a])/(2*c[a])-sum(v[i]*q for i,q in links.items()))/v[b]
 U=add(*[times(p,links[i])for i,p in enumerate(P)])
 W=trim(add(times(T,d),times(mul(U,U),-1)))
 if W:
  # W is a real polynomial square. Factor out its leading coefficient.
  if W[-1]<=0 or len(W)%2!=1:raise ValueError('not a square times a positive scalar')
  beta=W[-1];r=[F(1)]
  for k in range(1,len(W)//2+1):
   r.append((W[-k-1]/beta-sum(r[j]*r[k-j]for j in range(1,k)))/2)
  r.reverse()
  if times(mul(r,r),beta)!=W:raise ValueError('not an exact summary: rounded or inconsistent')
  t=[evaluate(r,-u)/cc for u,cc in zip(z,c)]
 else:beta=F(0);t=[F(0)]*n
 G=[[(links[i]*links[j]+beta*t[i]*t[j])/d for j in range(n)]for i in range(n)]
 if any(G[i][i]!=2*F(s['sample_variance'][i])for i in range(n)):raise ValueError('variance mismatch')
 return G
def sqfree_witness(p):
 # A full-degree square-free reduction mod a prime certifies a square-free polynomial over Q.
 p=trim(p[:]);d=lcm(*(a.denominator for a in p));a=[int(v*d)for v in p]
 q=gcd(*a);a=[v//q for v in a]
 for prime in (1009,1013,1019,1031,10007,65537,1000003):
  if a[-1]%prime==0:continue
  A=[x%prime for x in a];B=trim([x%prime for x in derivative(A)])
  while B:
   while len(A)>=len(B):
    k=A[-1]*pow(B[-1],-1,prime)%prime
    for i in range(1,len(B)+1):A[-i]=(A[-i]-k*B[-i])%prime
    trim(A)
   A,B=B,A
  if len(A)==1:return prime
 return None
def count(record):
 z,P,T=modulus(record['summary']);n=len(z)
 # Strip known double real roots due to zero variance
 t=T[:];k=n
 for v,a in zip(z,record['summary']['sample_variance']):
  if F(a):continue
  k-=1
  for _ in range(2):
   for j in range(len(t)-2,-1,-1):t[j]-=v*t[j+1]
   assert t[0]==0;t=t[1:]
 if k<2:return [k,1,None]
 if t[-1]==0:return [k,None,None]
 cert=sqfree_witness(t)
 return [k,2**(k-2)if cert else None,cert]
def data():
 P={}
 for batch,file in [('prior','panels'),('X','external')]:
  for k,p in json.loads(Path(file+'.json').read_bytes()).items():
   if not k.startswith('C')and len(p['columns'])==3:P[k]=[[F(x),*map(F,Y)]for x,j,Y in p['rows']if F(x)>0]
 return P
def main():
 from reader import dump,write,Counter
 out={};rows=[]
 for key,R in data().items():
  G=samplegram(R)
  for h in [1,2]:
   w=supplement(R,h)
   assert recover(w)==G
   q,N,cert=count(w)
   out[key+' '+str(h)]=w
   rows.append([key,h,len(R),q,N,cert,len(w['links']),int(all(all(u==v for u,v in zip(a,b))for a,b in zip(G,recover(w))))])
 assert len(out)==136
 print(Counter(r[4]for r in rows),[r for r in rows if not r[4]])
 dump('restored',out)
 write('recovery','key h rows active matrices proof_prime added exact',rows)
 for k in ['X8','R4D1']:dump('example_'+k,out[k+' 1'])
def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'),parse_float=str)
if __name__=='__main__':
 if len(sys.argv)==1:main()
 elif sys.argv[1]=='build':
  print(json.dumps(supplement(read(sys.argv[2]),int(sys.argv[3])),indent=1,default=str))
 elif sys.argv[1]=='restore':
  print(json.dumps(recover(read(sys.argv[2])),indent=1,default=str))
 else:raise ValueError('build rows.json exponent | restore summary.json')
