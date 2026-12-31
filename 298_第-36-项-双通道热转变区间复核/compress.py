"""Build a sparse certificate for the window-wide interval, conditional on H and the tolerated error."""
from bounds import *
import json
def torow(u,n):return (u//(2*n),u%n)
def offsets(v,n):return [2*j*n+i+k*n for j,i in v for k in range(2)]+list(range(6*n,6*n+8))
def loc(t,w,H,x):
 if w<=0:return x[-1]
 if w>=1:return x[0]
 return float(np.clip(1/(1/(K+t)+np.log(w/(1-w))/H)-K,x[0],x[-1]))
def solve_set(P,Q,b,t,H,x,ids,s):
 ii=offsets(ids,len(x))
 sol=solve(P[ii],Q[ii],b,s)
 if not sol.success:return None
 return loc(t,sol.x[-1],H,x)
def go():
 out=[];zs=[];supp=[]
 for v in read('reference'):
  i=int(v['id']);g,x,y,*_=obs(i);t,H,d=map(float,[v['t'],v['H'],v['tol']])
  P,Q,b=lp(x,y,y[:,1]/y[:,0],t,H,d,'C')
  n=len(x);ids=set();pair=[]
  ts=[];active=[]
  for sign in [-1,1]:
   sol=solve(P,Q,b,sign);assert sol.success
   ix=np.flatnonzero(-sol.ineqlin.marginals>1e-10)
   assert len(ix)<=9
   jj={torow(int(k),n)for k in ix if k<6*n}
   ids.update(jj)
   weights={int(k):float(-sol.ineqlin.marginals[k])for k in ix}
   if sol.lower.marginals[-1]>1e-10:weights[-1]=float(sol.lower.marginals[-1])
   if sol.upper.marginals[-1]<-1e-10:weights[-2]=float(-sol.upper.marginals[-1])
   assert not np.any(sol.lower.marginals[:8])
   ts.append(loc(t,sol.x[-1],H,x))
   pair.append(weights)
  ids=sorted(ids)
  stored=[[j,h,float(x[h]),float([y[:,1]/y[:,0],*y.T][j][h])]for j,h in ids]
  for j,h,a,c in stored:supp.append([i,['ratio','330','350'][j],h,a,c])
  zs.append(dict(id=i,n=n,t=t,H=H,left=x[0],right=x[-1],tol=d,points=stored,weights=pair))
  nine=[(j,int(h))for h in np.rint(np.linspace(0,n-1,9)) for j in range(3)]
  cts=[solve_set(P,Q,b,t,H,x,ids,s) for s in (-1,1)]
  nineT=[solve_set(P,Q,b,t,H,x,nine,s)for s in (-1,1)]
  if None in cts+nineT:print('failed sparse',i,cts,nineT,flush=True)
  out.append([i,g,n,len(ids),len(set(k[1]for k in ids)),*ts,*cts,*nineT])
  if i%20==0:print(i,flush=True)
 Path('sparse.json').write_text(json.dumps(zs,separators=(',',':'),allow_nan=False),encoding='utf8')
 save('stored','id kind index temperature value',supp)
 save('compression','id group n saved temperatures low high stored_low stored_high uniform_low uniform_high',out)
 a=np.array(out,float)
 print('range count',np.min(a[:,3]),np.median(a[:,3]),np.max(a[:,3]))
 print('max endpoint error',np.nanmax(abs(a[:,5:7]-a[:,7:9])),'median uniform',np.nanmedian(np.max(abs(a[:,5:7]-a[:,9:11]),axis=1)))
if __name__=='__main__':go()
