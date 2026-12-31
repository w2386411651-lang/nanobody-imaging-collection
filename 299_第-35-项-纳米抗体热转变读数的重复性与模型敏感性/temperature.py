"""Secondary analysis. Refit a digitized signal via variable projection. No biological design."""
from repeat import *
from scipy.signal import savgol_filter
from scipy.optimize import least_squares, minimize_scalar
from scipy.special import expit
def load_npz():
 p=Path('source/traces.npz')
 assert sha256(p.read_bytes()).hexdigest()=='497d2a3f6f0dad64ddce8ab6e5bd9bb63d708de9b4d6d126a6d8f465e713311f'
 return np.load(p,allow_pickle=False)
def axis(z,i):
 x=z['x'+i];y=z['y'+i]
 u=np.linspace(22.,95.,len(y));assert len(y)==len(x)+2 and max(abs(u[1:-1]-x))<1e-10
 return u
def material(z,i):
 group,t,h,a,b,c,d,ss,chi,r2,U,V=z['q'+i];xx,yy=z['fit'+i]
 def model(x,g=0,scale=1.):
  arg=h*scale*(1/(t+g)-1/(x+g))
  return (a+c*x)*(1-expit(arg))+(b+d*x)*expit(arg)
 checks=[np.max(abs(model(xx,g,k)-yy))for g,k in [(0,1.),(273.15,1.),(273.15,((273.15+t)/t)**2)]]
 assert checks[0]<1e-10 and min(checks[1:])>1e-8
 full=axis(z,i);y=z['y'+i]
 n=round(ss/chi+6)if np.isfinite(chi)else len(full)
 assert n==len(full)-(200 if int(i)in [24,71]else 0)
 x=full[:n];w=savgol_filter(y[:n],21,2,mode='interp')
 computed=sum((w-model(x))**2)
 checks.extend([abs(computed/ss-1),abs((1-computed/sum((w-w.mean())**2))-r2)])
 assert max(checks[-2:])<1e-8
 return int(group),t,abs(h)/t**2,ss,x,w,checks
def design(x,t,k,g):
 p=expit(k*(x-t)*(t+g)/(x+g));u=(x-x.mean())/np.ptp(x)
 return np.column_stack((np.ones_like(x),u,p,p*u))
def projection(x,y,t,k,g):
 A=design(x,t,k,g)
 b,_,rank,_=np.linalg.lstsq(A,y,rcond=1e-12)
 return A@b-y,b,rank
def optimize(x,y,t,k,g):
 scale=np.ptp(y)
 bounds=([x[0],np.log(.002)],[x[-1],np.log(50.)])
 def loss(q):return projection(x,y,q[0],np.exp(q[1]),g)[0]/scale
 q=np.clip([t,np.log(k)],*bounds)
 r=least_squares(loss,q,bounds=bounds,ftol=2e-13,gtol=2e-13,xtol=2e-13,x_scale=[5,1],max_nfev=400)
 t,k=r.x[0],np.exp(r.x[1]);res,b,rank=projection(x,y,t,k,g)
 return dict(t=t,k=k,ss=res@res,ok=bool(r.success and rank==4),boundary=bool(any(r.active_mask) or min(t-x[0],x[-1]-t)<1e-4 or k<.00201 or k>49.99))
def multistart(x,y,t,k,g):
 starts=[(t,k),(t,max(.01,k/2)),(t,k*2),(t-4,k),(t+4,k)]
 z=[optimize(x,y,u,h,g)for u,h in starts]
 best=min(z,key=lambda r:r['ss'])
 return z[0],best,len([a for a in z if a['ok'] and abs(best['t']-a['t'])<.001]),sum(not a['ok']for a in z)
def summary(vals):
 vals=arr(vals)
 return dict(n=len(vals),median=np.median(abs(vals)),mean=np.mean(abs(vals)),signed=np.mean(vals),max=max(abs(vals)),q90=np.quantile(abs(vals),.9),above=[int(np.sum(abs(vals)>v))for v in (.1,.25,.5,1)],positive=int((vals>0).sum()))
def both(r):
 v=arr(r);assert v.shape[1]==2
 return dict(single=summary(v.flatten()),average=summary(v.mean(1)),sign=int(np.sum(v[:,0]*v[:,1]>0)),r=cor(*v.T))
def fit(x,y,t,k):
 res=[];d=[]
 for g in (0.,273.15):
  f,b,c,fail=multistart(x,y,t,k,g)
  res.extend([f['t'],f['k'],f['ss'],int(f['ok']),int(f['boundary']),b['t'],b['ss'],c,fail,int(b['boundary'])]);d.append((f,b))
 diffs=[d[1][j]['t']-d[0][j]['t']for j in (0,1)]
 return res+diffs
HEADER=' '.join(p+h for p in ['c','k']for h in 'T_slope_rss_ok_bound_bestT_bestRSS_concur_fail_bestbound'.split('_'))+' shift best_shift'
def run():
 z=load_npz();tuples=[];out=[];archive=rows('fit_match.csv')
 ix={int(r['archive_index']):[int(r['row']),r['choice']]for r in archive}
 for j in range(1,95):
  g,t,k,ss,x,w,checks=material(z,str(j));row,mode=ix.get(j,('','unmatched'))
  ans=fit(x,w,t,k)
  out.append([j,g,row,mode,len(x),t,k,ss,*checks,*ans]);tuples.append([g,*checks,ans[0]-t,ans[-2],ans[-1]])
 write('ratio','id group row use n Tfile slope_file rss_file grid_C grid_K grid_Kequal relative_RSS abs_R2 '+HEADER,out)
 print('grid maxima and absolute refit shifts',np.max(abs(arr(tuples)[:,1:]),axis=0))
 for m in ['all','both','ratio','unmatched']:
  g={}
  for q in out:
   if m=='all'or q[3]==m:g.setdefault(q[1],[]).append(q[-2])
  print(m,both([v for v in g.values()if len(v)==2]))
if __name__=='__main__':run()
