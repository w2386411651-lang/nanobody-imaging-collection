"""Paired statistical analysis. All resampling units are intact rows."""
import sys,os
sys.path.insert(0,'../../.research-deps')
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from spread import *
import numpy as np
from scipy.stats import rankdata,fisher_exact
def arr(x):return np.array(x,dtype=float)
def cen(x):return x-x.mean(axis=-1,keepdims=True)
def cor(x,y):
 a,b=cen(x),cen(y)
 return (a*b).sum(axis=-1)/np.sqrt((a*a).sum(axis=-1)*(b*b).sum(axis=-1))
def pm(x,y):
 n=len(x);return float(cen(x)@cen(y)/(n-1))
def moments(x,y):
 v=pm(x,x);w=pm(y,y);c=pm(x,y)
 assert abs((v+w)/2-c-np.var(x-y,ddof=1)/2)<1e-12
 f=lambda u:dict(mean=np.mean(u),sd=np.std(u,ddof=1),median=np.median(u),mae=np.abs(u).mean())
 return dict(n=len(x),r=cor(x,y),rs=cor(rankdata(x),rankdata(y)),cov=c,v1=v,v2=w,half_diff_var=(v+w)/2-c,d1=f(x),d2=f(y),same=int(np.sum(x*y>0)),mean_product=(x*y).mean())
def bootstrap(d,e,m,t,seed):
 RNG=np.random.default_rng(seed)
 part=[]
 for j in range(20):
  ix=RNG.integers(0,len(d),size=(1000,len(d)))
  x,y=d[ix],e[ix];a,b=m[ix],t[ix]
  r=(a-b)**2;c=(x+y)**2/4;i=(x-y)**2/4;tot=r+c+i
  part.append(np.stack([cor(x,y),cor(rankdata(x,axis=1),rankdata(y,axis=1)),(cen(x)*cen(y)).sum(1)/(len(d)-1),c.sum(1)/tot.sum(1),np.mean(c/tot,1),(np.sqrt(tot/3)-np.sqrt(r/2)).mean(1),np.mean(x*y>0,axis=1),np.mean(np.sqrt(r/2),1),np.mean(np.sqrt(tot/3),1)],axis=1))
 vals=np.vstack(part);assert len(vals)==20000
 return dict(zip(['r','rs','cov','pooled_channel','equal_channel','sd_difference','same','run_sd','four_sd'],np.quantile(vals,[.025,.975],axis=0).T.tolist()))
def perm(x,y,order,size,seed):
 # Comparison tolerance counts near ties in the upper tail.
 rng=np.random.default_rng(seed)
 X=x[order].reshape(-1,size);Y=y[order].reshape(-1,size)
 a,b=cen(X),cen(Y)
 obs=np.sum(a*b);ge=0
 for _ in range(50):
  ix=np.argsort(rng.random((1000,*X.shape)),axis=2)
  vals=(np.take_along_axis(b[None,:,:],ix,axis=2)*a).sum((1,2))
  ge+=int((vals>=obs-1e-12).sum())
 return dict(bins=len(a),within_r=cor(a.flatten(),b.flatten()),ge=ge,N=50000,p=(ge+1)/50001)
def cv(d,e,m,k):
 n=len(d);ids=np.arange(n);fold=np.floor(ids*k/n).astype(int)
 preds={tag:np.empty(n)for tag in ['zero','constant','copy','offset','m','d','m+d']}
 for j in range(k):
  ts=(fold==j);tr=~ts
  preds['zero'][ts]=0;preds['constant'][ts]=np.mean(e[tr]);preds['copy'][ts]=d[ts]
  preds['offset'][ts]=d[ts]+np.mean(e[tr]-d[tr])
  for label,cols in [('m',[m]),('d',[d]),('m+d',[m,d])]:
   X=np.column_stack([np.ones(n)]+cols)
   preds[label][ts]=X[ts]@np.linalg.lstsq(X[tr],e[tr],rcond=None)[0]
 result={s:dict(rmse=np.sqrt(np.mean((e-q)**2)),mae=np.mean(np.abs(e-q)))for s,q in preds.items()}
 return result,preds
def domain(v,w,c,r):
 # The determinant of the remaining error covariance gives the sharp feasible interval.
 if r==1:
  return [0.,min(v,w,(v*w-c*c)/(v+w-2*c))]if v+w!=2*c else [0.,v]
 if not r:return [c,c]if 0<=c<=min(v,w)else None
 a=1-r*r;b=r*r*(v+w)-2*c;h=c*c-r*r*v*w
 delta=b*b-4*a*h
 if delta<0:return None
 l=max(0.,(-b-sqrt(delta))/(2*a));u=min(v,w,(-b+sqrt(delta))/(2*a))
 return [l,u] if u>=l else None
def run():
 R=load();S=20261228
 Q=[q for q in R if 'a1'in q and 'a2'in q];n=len(Q);assert n==100
 a,b,c,d=arr([[q[k]for k in ('a1','b1','a2','b2')]for q in Q]).T
 x=b-a;y=d-c;m=(a+b)/2;t=(c+d)/2;ii=np.arange(n)
 main=moments(x,y)
 control=[q for q in R if 'ratio1'in q and 'ratio2'in q]
 ratios=[sd([q['ratio1'],q['ratio2']])for q in control]
 assert len(ratios)==22
 tab=[[int(((x*s>0)&(y*j>0)).sum())for j in [1,-1]]for s in [1,-1]]
 exact=fisher_exact(tab,alternative='greater').pvalue
 tests=dict(main=perm(x,y,ii,n,S),by_row=perm(x,y,ii,10,S+1),by_temp=perm(x,y,np.argsort(m),10,S+2))
 cvout={};checks=[]
 for name,f,e,u in [('D1-D2',x,y,m),('D2-D1',y,x,t)]:
  for fold in (n,5):
   ans,forecasts=cv(f,e,u,fold);cvout[name+'_'+str(fold)]=ans
   for key,v in ans.items():checks.append([name,fold,key,v['rmse'],v['mae'],1-v['rmse']/ans['constant']['rmse']])
 write('prediction','direction folds predictor rmse mae relative_rmse_drop',checks)
 trims={'largest5':np.argsort(np.maximum(np.abs(x),np.abs(y)))[:-5],'largest10pooled':np.argsort(abs(x+y))[:-10]}
 for k in range(5):trims['drop_block'+str(k)]=ii[ii//20!=k]
 sens={k:moments(x[i],y[i])for k,i in trims.items()}
 influence=[cor(np.delete(x,j),np.delete(y,j))for j in ii]
 def resid(f,z):
  X=np.column_stack([np.ones(n),z])
  return f-X@np.linalg.lstsq(X,f,rcond=None)[0]
 for label,z1,z2 in [('run_mean',m,t),('index',ii,ii),('pooled_mean',(m+t)/2,(m+t)/2)]:
  sens[label]=moments(resid(x,z1),resid(y,z2))
 rep={}
 for z in (0,.5,1,2):
  yes=(x*y>0)&(np.minimum(abs(x),abs(y))>z)
  rep[str(z)]=dict(same_beyond=int(yes.sum()),D1_only=int((abs(x)>z).sum()),D2_only=int((abs(y)>z).sum()),both_beyond=int((np.minimum(abs(x),abs(y))>z).sum()))
 from itertools import combinations
 rev=[]
 for q,p in combinations(Q,2):
  r,s,f,g=[q[k]-p[k]for k in ['a1','b1','a2','b2']]
  rev.append((r*s<0,f*g<0,r*f>0,min(map(abs,[r,s,f,g]))))
 cross=dict(d1=sum(i for i,j,k,w in rev),d2=sum(j for i,j,k,w in rev),both=sum(i and j for i,j,k,w in rev),same_reverse={str(z):sum(i and j and k and w>F(z)for i,j,k,w in rev)for z in (0,.25,.5,1)})
 out=dict(main=main,perm=tests,cv=cvout,table=tab,fisher=exact,rep=rep,rank_conflicts=cross,ratio_only=overview(ratios),
  boot=bootstrap(x,y,m,t,S),sensitivity=sens,loo_range=[min(influence),max(influence)],
  correlation_bound={str(r):domain(main['v1'],main['v2'],main['cov'],r)for r in [0,.25,.5,.75,.9,.95,.97,.99,1]})
 dump('analysis',out)
 print({k:v for k,v in out.items()if k not in ('sensitivity','cv')})
 print('sensitivity',[(k,round(m['r'],5))for k,m in sens.items()])
if __name__=='__main__':
 assert __debug__
 run()
