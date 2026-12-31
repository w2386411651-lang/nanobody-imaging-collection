"""Compare an a priori first-order change estimate with actual constrained refits."""
from single import *
G=273.15
def predict(x,y,t,k):
 A=design(x,t,k,0);b=np.linalg.lstsq(A,y,rcond=1e-12)[0]
 u=(x-x.mean())/np.ptp(x)
 def calc(param,s):
  t,l,a,c,h,d=param;k=np.exp(l)
  z=k*(x-t)*t/x+s*k*(x-t)**2*G/(x*(x+G))
  dt=k*(x-2*t)/x-s*2*k*(x-t)*G/(x*(x+G))
  p=1/(1+np.exp(-z))
  m=a+c*u+p*(h+d*u)
  r=(h+d*u)*p*(1-p)
  J=np.column_stack([r*dt,r*z,u*0+1,u,p,u*p])
  return J,m-y,r*k*(x-t)**2*G/(x*(x+G))
 with np.errstate(over='ignore',invalid='ignore'):
  v=np.r_[t,np.log(k),b];J,e,g=calc(v,0)
  ans=np.linalg.lstsq(J,-g,rcond=1e-12);first=ans[0][0]
  solo=-np.dot(J[:,0],g)/np.dot(J[:,0],J[:,0])
  ideal=(np.pi**2/3-2)*G/(t*(t+G)*k*k)
  # Optional derivative of stationary equations via complex steps, retaining residual curvature.
  def grad(q,s):
   j,r,_=calc(q,s);return j.T@r
  q=1e-18j
  H=np.column_stack([grad(v+u1*q,0).imag/q.imag for u1 in np.eye(6)])
  rhs=-grad(v,q).imag/q.imag
  second=np.linalg.solve(H,rhs)[0]if np.isfinite(H).all() and np.isfinite(rhs).all() else ''
 return [int(ans[2]),first,ideal,solo,second]
def grid(x,y,g,base=None):
 starts=[(t,k)for t in np.quantile(x,[.15,.3,.45,.6,.75,.9])for k in [.15,.6,1.5]]
 if base is not None:starts.append((base['t'],base['k']))
 res=[optimize(x,y,t,k,g) for t,k in starts];best=min(res,key=lambda a:a['ss'])
 return best,sum(abs(a['t']-best['t'])<.001 for a in res),sum(not a['ok'] for a in res)
def external_one(x,y):
 base,cc,cf=grid(x,y,0)
 first=optimize(x,y,base['t'],base['k'],0)
 new=optimize(x,y,base['t'],base['k'],G)
 wide,kc,kf=grid(x,y,G,first)
 p=predict(x,y,first['t'],first['k'])
 good=int(p[0]==6 and all(v['ok']and not v['boundary']for v in (base,first,new)))
 return [len(x),first['t'],first['k'],first['ss'],new['t'],new['ss'],new['t']-first['t'],*p,wide['t']-first['t'],wide['ss'],cc,cf,kc,kf,good]
def external():
 p=Path('source/external.csv');assert sha256(p.read_bytes()).hexdigest()=='cdc7018a81e44274ba2663dcf165c436db42c418ad2dc23e205cf3aa2e35b8ea'
 X={};out=[]
 for v in rows(p):
  X.setdefault((v['type'],v['unit'],v['rep']),[]).append([float(v['x']),float(v['y'])])
 for tag,item in X.items():
  x,y=arr(item).T;v=external_one(x,y)
  out.append([*tag,'full',*v])
  mask=abs(x-v[1])<=10
  if mask.sum()>=20:out.append([*tag,'local',*external_one(x[mask],y[mask])])
  if x[1]<x[0]:out.append([*tag,'trim',*external_one(x[1:],y[1:])])
  if tag[0]=='single':print(tag,v[-1],v[6],v[8],v[12],flush=True)
 write('external_results','type unit rep window n cT cslope crss kT krss shift rank tangent ideal solo second best_shift best_rss c_agree c_fail k_agree k_fail eligible',out)
def internal():
 z=load_npz();out=[]
 for kind in ['single','ratio']:
  for q in rows(kind+'.csv'):
   i=q['id'];h=q.get('channel','ratio')
   if kind=='single':
    X,Y,xx,yy,l,r,t=box(z,i,h);x=X[l:r+1];y=savgol_filter(Y[l:r+1],21,2)
   else:_,_,_,_,x,y,_=material(z,i)
   f=predict(x,y,float(q['cT']),float(q['cslope']))
   ok=int(f[0]==6 and all(q[a]=='1'for a in ['cok','kok'])and all(q[a]=='0'for a in ['cbound','kbound']))
   out.append([kind,i,h,q['row'],q['use'],q['shift'],*f,ok])
 write('internal_predictions','type id channel row use shift rank tangent ideal solo second eligible',out)
if __name__=='__main__':
 external();internal()
