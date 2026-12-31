"""Exact verification of all pairwise decisions, including diagonal dual certificates."""
from pair import *
import sys
sys.path.insert(0,'../../.research-deps')
import numpy as np
from scipy.optimize import minimize
def posdef(G):
 # Exact positive-pivot LDL, only for checking proposed integer duals.
 A=[[F(v)for v in row]for row in G]
 n=len(A)
 for i in range(n):
  if A[i][i]<=0:return False
  for j in range(i+1,n):
   t=A[j][i]/A[i][i]
   for k in range(i+1,n):A[j][k]-=t*A[i][k]
 return True
def diag_cert(M,A):
 n=len(A);N=n*n+1
 sign=1 if M<0 else -1
 T=sign*np.array(A,dtype=float)
 norm=np.max(abs(T));Q=T/norm
 def fun(phi):
  v=np.stack([np.cos(phi),np.sin(phi)],axis=1);qv=Q@v
  return -np.sum(qv*v),2*(v[:,1]*qv[:,0]-v[:,0]*qv[:,1])
 rng=np.random.default_rng(718)
 for i in range(15):
  phi=minimize(fun,rng.uniform(0,2*np.pi,n),jac=True,method='BFGS',options={'gtol':1e-11}).x
  g=np.cos(phi[:,None]-phi[None,:])
  l=(T*g).sum(axis=1)
  pad=(abs(M)-N-sum(l))*.9/n
  d=[round(float(v+pad))for v in l]
  slack=[[int(r==j)*d[r]-sign*A[r][j]for j in range(n)]for r in range(n)]
  if sum(d)+N<abs(M)and posdef(slack):
   return ('right'if M<0 else 'left'),dict(sign=sign,diag=d)
 return 'unknown',None
def finish():
 out={};rows=[];summary={}
 for pre in ['','external_']:
  p=get('external'if pre else'panels');t=get(pre+'matrices')
  for w in t:
   k=w['group'];h=w['h'];i=w['index'];M=w['M'];A=w['A'];E=len(A)**2+1
   rawsign=sgn(w['file']);meansign=sgn(M);key=w['key']
   choice=w['code'];proof=choice
   if choice=='pending':
    choice,proof=diag_cert(M,A);print(key,choice)
   if choice=='both':
    l,r=w['witness']
    assert l[0]==M+score(A,l[1])< -E and r[0]==M+score(A,r[1])>E
    proof='signs'
   else:assert choice==rawsign
   assert meansign!='tie?'and rawsign!='tie?'
   out[key]=dict(choice=choice,proof=proof)
   v=[(F(x),j)for x,j,Y in p[k]['rows']if F(x)>0]
   kd=math.sqrt(float(v[i][0]*v[i+1][0]/2))
   rows.append([pre or'development',k,p[k]['kind'],h,v[i][1],v[i+1][1],kd,2*kd,meansign,rawsign,choice,int(w['positive']),M/UNIT,w['file']/UNIT])
  for h in [1,2]:
   subset=[w for w in t if w['h']==h]
   choices=[w for w in subset if out[w['key']]['choice']=='both']
   info=dict(n=len(subset),both=len(choices),positive=sum(w['positive']for w in subset),both_positive=sum(w['positive']for w in choices),groups=dict(Counter(w['group']for w in choices)),flips=[w['key']for w in subset if sgn(w['M'])!=sgn(w['file'])])
   summary[pre+str(h)]=info;print(pre,h,info)
 dump('decisions',out);dump('totals',summary)
 write('comparisons','set key type h row1 row2 Kleft Kright one_curve file all_completions positive_guaranteed mean_delta file_delta',rows)
if __name__=='__main__':finish()
