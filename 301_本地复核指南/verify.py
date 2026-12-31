"""Independent exact polynomial identity and direct least-squares verification."""
from reader import *
from compact import build,query,poly,dot
def raw(p):
 return [[F(x),*map(F,y)]for x,j,y in p['rows']if F(x)>0]
def mul(p,q):
 a=[0]*(len(p)+len(q)-1)
 for i,v in enumerate(p):
  for j,w in enumerate(q):a[i+j]+=v*w
 return a
def direct(R,h,K):
 # Direct normal equations for individual amplitudes and common intercept
 g=[x**h/(x**h+K**h)for x,*y in R];gg=dot(g,g);u=sum(g)
 Y=list(zip(*(v[1:]for v in R)));n=len(g);m=len(Y)
 vals=[dot(g,l)for l in Y];b=(sum(sum(col)for col in Y)-u*sum(vals)/gg)/(m*(n-u*u/gg))
 a=[(v-b*u)/gg for v in vals];ma=mean(a)
 def sse(A):return sum((v-b-w*r)**2 for w,col in zip(A,Y)for v,r in zip(col,g))
 return dict(common_rss=sse([ma]*m),individual_rss=sse(a),baseline=b,average_amplitude=ma)
def identity(R,S):
 # Multiply out the squared vector polynomial directly. Compare all 2n-1 coefficients.
 h=S['h'];z=[v[0]**h for v in R];n=len(z);m=S['m']
 D=poly(z);P=[v*(n-k)*(n-k-1)*D[k]for k,v in enumerate(S['extra'])]
 Fg=[[r*v for v in poly(z[:i]+z[i+1:])]for i,r in enumerate(z)]
 right=mul(P,D);left=[F(0)]*(2*n-1);O=S['means']
 for i,w in enumerate(Fg):
  for j,v in enumerate(mul(w,w)):right[j]+=v*(m-1)*S['sample_variance'][i]
 for c in range(1,m+1):
  T=[sum((R[i][c]-O[i])*Fg[i][j]for i in range(n))for j in range(n)]
  for j,v in enumerate(mul(T,T)):left[j]+=v
 assert left==right
def run(P):
 out={};rows=[];calls=0
 for k,p in P.items():
  if k.startswith('C'):continue
  R=raw(p);x=[a[0]for a in R];n=len(x);m=len(R[0])-1
  assert n>=4 and m>=3
  y=[v for u in R for v in u[1:]];D2=(max(y)-min(y))**2
  for h in [1,2]:
   s=build(R,h);identity(R,s)
   copy=s.copy();copy['extra']=[round(v/D2,6)*D2 for v in s['extra']]
   err=F(0)
   for K in x:
    r=direct(R,h,K);test=query(s,K)
    assert test==r
    err=max(err,abs(query(copy,K)['individual_rss']-test['individual_rss'])/D2)
    calls+=1
   assert err<=F(n-1,2*10**6)
   rows.append([k,h,n,m,n*(n-1)//2,n-1,float(err),float(F(n-1,2*10**6))])
   out[k+' '+str(h)]=s
   if k=='R4D1'and h==1:dump('example',R);dump('compressed',s)
 dump('summaries',out)
 write('precision','key exponent rows m offdiag extra max_error_over_D2 bound_over_D2',rows)
 print('exact identities',len(out),'direct',calls,'matrix',sum(row[4]for row in rows),'stored',sum(row[5]for row in rows),'err',max(v[6]for v in rows))
if __name__=='__main__':run(get('panels'))
