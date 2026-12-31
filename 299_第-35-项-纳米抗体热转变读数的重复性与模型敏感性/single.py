"""Reverse check plotting grids and candidate smoothing windows."""
from temperature import *
def infer(x,y,t,g):
 def r(l):return projection(x,y,t,np.exp(float(np.asarray(l).ravel()[0])),g)[0]/np.ptp(y)
 def f(l):
  v=r(l);return v@v
 u=min(np.linspace(-6,4,45),key=f)
 res=least_squares(r,[u],bounds=(-7,6),ftol=2e-14,gtol=2e-14,xtol=2e-14,max_nfev=80)
 return np.exp(res.x[0])
def box(z,i,h):
 x=axis(z,i);xx,yy=z[h+'fit'+i]
 s=(xx[-1]-xx[0])/202
 ends=(arr([xx[0]+s,xx[-1]-s])-x[0])/(x[1]-x[0])
 assert np.max(abs(ends-np.rint(ends)))<1e-7
 l,r=map(int,np.rint(ends));assert 0<=l<r<len(x)
 t=z['q'+i][-1 if h=='a'else -2]
 return x,z[h+i],xx,yy,l,r,t
def sample(z,i,h):
 x,Y,xx,yy,l,r,t=box(z,i,h)
 k=infer(xx[::3],yy[::3],t,0)
 k2=infer(xx[::3],yy[::3],t,273.15)
 ec=max(abs(projection(xx,yy,t,k,0)[0]))/np.ptp(yy)
 ek=max(abs(projection(xx,yy,t,k2,273.15)[0]))/np.ptp(yy)
 out=[int(i),h,l,r,t,k,ec,ek]
 sl=slice(l,r+1);X=x[sl]
 for y in [Y[sl],savgol_filter(Y,21,2)[sl],savgol_filter(Y[sl],21,2)]:
  u=optimize(X,y,t,k,0)
  res,b,_=projection(X,y,t,k,0)
  p=expit(k*(xx-t)*t/xx);v=(xx-X.mean())/np.ptp(X)
  gap=max(abs(b[0]+b[1]*v+p*(b[2]+b[3]*v)-yy))/np.ptp(yy)
  out.extend([u['t']-t,gap])
 return out
def test():
 z=load_npz()
 for n in [1,2,12,24,28,47]:
  for h in 'ab':print(n,h,*['%.3g'%v for v in sample(z,str(n),h)[4:]])
def run():
 z=load_npz();out=[];info={r['archive_index']:r for r in rows('fit_match.csv')}
 for i in map(str,range(1,95)):
  a=info.get(i,{});tag=a.get('choice','unmatched')
  for h in 'ab':
   w=sample(z,i,h)
   x,y,xx,yy,l,r,t=box(z,i,h);k=w[5]
   sl=slice(l,r+1);Y=savgol_filter(y[sl],21,2)
   ans=fit(x[sl],Y,t,k)
   out.append([*w,int(z['q'+i][0]),a.get('row',''),tag,x[r]-x[l],*ans])
  if int(i)%15==0:print(i,flush=True)
 write('single','id channel left right Tfile slope_file grid_C grid_K raw_dt raw_err smoothcut_dt smoothcut_err cutsmooth_dt cutsmooth_err group row use span '+HEADER,out)
 print('done',len(out))
if __name__=='__main__':run()
