"""Post hoc: separate the freedom to re-estimate baselines and local slope."""
from single import *
def one(x,y,t,k):
 A=design(x,t,k,0);b=np.linalg.lstsq(A,y,rcond=1e-12)[0]
 def fixed(signal,free_k):
  def resid(p):
   v=design(x,p[0],np.exp(p[1])if free_k else k,273.15)
   return (v@b-signal)/np.ptp(signal)
  opt=least_squares(resid,[t,np.log(k)]if free_k else [t],bounds=([x[0],np.log(.002)],[x[-1],np.log(50.)])if free_k else ([x[0]],[x[-1]]),xtol=1e-13,ftol=1e-13,gtol=1e-13,max_nfev=600)
  assert opt.success and not any(opt.active_mask)
  return opt.x[0]-t
 def base(signal):
  val=least_squares(lambda p:projection(x,signal,p[0],k,273.15)[0]/np.ptp(signal),[t],bounds=([x[0]],[x[-1]]),ftol=1e-13,gtol=1e-13,xtol=1e-13)
  assert val.success and not any(val.active_mask)
  return val.x[0]-t
 r=[]
 for u in (y,A@b):
  w=optimize(x,u,t,k,273.15);assert w['ok']and not w['boundary']
  r.extend([fixed(u,False),fixed(u,True),base(u),w['t']-t])
 assert r[4]>=-1e-8
 return r
def run():
 z=load_npz();out=[]
 for q in rows('single.csv'):
  if q['use']!='both':continue
  i,h=q['id'],q['channel']
  X,Y,xx,yy,l,r,t=box(z,i,h);x=X[l:r+1];y=savgol_filter(Y[l:r+1],21,2)
  a=one(x,y,float(q['cT']),float(q['cslope']))
  assert abs(a[3]-float(q['shift']))<1e-4
  out.append([i,h,q['row'],*a])
 write('freedom','id channel row t_only t_slope t_base t_all clean_only clean_slope clean_base clean_all',out)
 v=arr([w[3:]for w in out]);print(len(v),(v<0).sum(0),np.median(v,0),np.min(v,0),np.max(v,0))
if __name__=='__main__':run()
