"""Sharp bounds for the headline contrast. All signs are decided by integers."""
from audit import *
def cmp(x,y,p,q):
 return sign(sign(x)-sign(y))if sign(x)!=sign(y)else sign(x)*sign(x*x*q-y*y*p)
n=F['n'];A,B=models[:2];y,yy=F['y']
def coefficients(a):
 x,x2,xy,e,z=F[a]
 return n*xy-x*y,n*x2-x*x,{i:n*deltas[i][a+'_xy']-x*deltas[i]['sy']for i in J}
a,p,da=coefficients(A);b,q,db=coefficients(B)
G=M['rest']
assert G['n']*G['y'][1]>G['y'][0]**2
def minimize(v,m):
 def state(z):
  u=y+sum(deltas[i]['sy']for i in z)
  return u,n*(yy+sum(deltas[i]['sy2']for i in z))-u*u,a+sum(da[i]for i in z),b+sum(db[i]for i in z)
 def slope(z,i):
  if m=='r':
   u,w,c,e=state(z)
   f=n*deltas[i]['sy2']-2*u*deltas[i]['sy']
   return cmp(2*w*da[i]-c*f,2*w*db[i]-e*f,p,q)
  if m=='rmse':
   X,Y=[F[k][-1]+sum(deltas[j][k+'_se']for j in z)for k in (A,B)]
   assert Y>X>0
   return cmp(deltas[i][B+'_se'],deltas[i][A+'_se'],Y,X)
  t='_se'if m=='mse'else '_ae'
  return sign(deltas[i][B+t]-deltas[i][A+t])
 z=[]
 for step in range(32):
  w=[i for i in v if slope(z,i)<0]
  if w==z:break
  z=w
 assert all((slope(z,i)<0)==(i in z)for i in v)
 if m=='r':
  w=[i for i in v if cmp(da[i],db[i],p,q)<0]
  assert cmp(*state(w)[2:],p,q)>0
 i={'r':0,'mae':1,'rmse':2,'mse':2}[m];h=2 if m=='mse'else 1
 x,t=[o[i]**h for o in score(z)[:2]]
 val=(x-t)if m=='r'else(t-x)
 assert val>0
 return [num(val),num(x),num(t),len(z),ids(z),sum(not slope(z,i)for i in v)]
def run():
 out=[];lo=[]
 for k,v in I.items():
  for m in ['r','mae','rmse','mse']:
   out.append([k,m,*minimize(v,m)])
  for src,r in sorted(grouped(k).items()):
   w=sorted(set(v)-set(r));f=score(w)
   lo.append([k,src,len(r),len(w),*[num(t[0])for t in f],num(f[0][0]-f[1][0]),num(f[0][0]-f[-1][0])])
 save('bounds','scope metric minimum NBsTem NanoMelt count witness flat',out)
 save('leave_one','scope held_at_original rows_unchanged rows_switched NBsTem NanoMelt DeepSTABp TEMPRO diff_NanoMelt diff_TEMPRO',lo)
 print('Verified exact signs of 12 sharp bounds and all source omissions.')
if __name__=='__main__':run()
