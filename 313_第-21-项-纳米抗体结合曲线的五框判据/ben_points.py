"""Fixed printed K check on the Fig. 1 symbols; not fits to experimental observations."""
from ben import a,cfg,np,csv
# Manual seeds (one per black dot); x centers as recorded for the occlusion masks.
seeds={'ben_A':[494,494,486,471,441,399,292,257,255,227,207],
       'ben_B':[490,467,447,419,396,355,294,263,227,202,162,205,186],
       'ben_C':[486,442,404,367,329,318,240,189,167,170,165]}
printed={'ben_A':(.547,.9064),'ben_B':(.168,.9831),'ben_C':(.099,.9937)}
def locate(px,py,rx=6.5,ry=7):
 rows,cols=np.mgrid[py-11:py+12,px-11:px+12]
 w=(255.-a[rows,cols])/255.
 offsets=np.arange(-2,2.01,.125)
 dx,dy=np.meshgrid(offsets,offsets)
 r=np.hypot((cols[None]-px-dx.ravel()[:,None,None])/rx,(rows[None]-py-dy.ravel()[:,None,None])/ry)
 disk=np.clip(.5+(1-r)*rx,0,1)
 cost=((disk-w[None])**2).sum((1,2))
 k=cost.argmin()
 return px+dx.ravel()[k],py+dy.ravel()[k]
def quality(X,Y,K):
 w=X/(X+K)
 scale=(w@Y)/(w@w)
 err=Y-scale*w
 return 1-(err@err)/((Y-Y.mean())@(Y-Y.mean()))
def envelope(xpx,ypx,o,z,s,l,k,e,ds=.5):
 # Independent conservative relaxation of a common scale, plus K rounding.
 y=z-ypx
 xx=xpx-o
 lo=10**(l+np.minimum((xx-e)/(s-ds),(xx-e)/(s+ds)))
 hi=10**(l+np.maximum((xx+e)/(s-ds),(xx+e)/(s+ds)))
 qlo=lo/(lo+k+.0005);qhi=hi/(hi+k-.0005)
 X=10**(l+xx/s)
 q=X/(X+k);b=(y@q)/(q@q)
 sse_hi=np.sum(np.maximum(abs(y-e-b*qhi),abs(y+e-b*qlo))**2)
 # Interval SSE lower bound over all nonnegative scales using convex derivative.
 u,v=0,10000
 def deriv(B):
  return qlo@np.maximum(B*qlo-y-e,0)-qhi@np.maximum(y-e-B*qhi,0)
 assert deriv(u)<0 and deriv(v)>0
 for _ in range(50):
  m=(u+v)/2
  if deriv(m)<0:u=m
  else:v=m
 sse_lo=np.sum((np.maximum(u*qlo-y-e,0)+np.maximum(y-e-v*qhi,0))**2)
 t=np.linalg.norm(y-y.mean());r=e*np.sqrt(len(y))
 return 1-sse_hi/(t-r)**2,1-sse_lo/(t+r)**2
def main():
 data=[]
 for key,(o,z,s,l,_,L,H,m)in cfg.items():
  assert len(m)==len(seeds[key])
  px,py=np.array([locate(i,j)for i,j in zip(m,seeds[key])]).T
  x=10**(l+(px-o)/s);y=z-py;K,R=printed[key]
  data.extend((key,*pt)for pt in zip(px,py,np.round(x,7),y))
  q0=quality(x,y,K);q1=quality(x[1:],y[1:],K);q2=quality(np.r_[0,x[1:]],y,K)
  print(key,'R2 printed, shown, omit left, left as zero',np.round([R,q0,q1,q2],7))
  if key!='ben_A':
   # Geometric existence only; leave the axis point alone. The original data are never changed.
   p=x/(x+K);direction=np.sign(y-p*(y@p)/(p@p));direction[0]=0
   lo,hi=0.,2.
   assert q0>R>quality(x,y+hi*direction,K)
   for _ in range(45):
    b=(lo+hi)/2
    if quality(x,y+b*direction,K)>R:lo=b
    else:hi=b
   print('illustrative allowed vertical shift',b)
   assert abs(quality(x,y+b*direction,K)-R)<1e-10
  for e in (1,2,3):
   allpts=envelope(px,py,o,z,s,l,K,e)
   skip=envelope(px[1:],py[1:],o,z,s,l,K,e)
   if key=='ben_A':assert min(allpts[0],skip[0])>R+.00005
   print(e,'outer bounds',np.round([*allpts,*skip],6))
  for rx,ry in [(6,6.5),(7,7.5)]:
   u,v=np.array([locate(i,j,rx,ry)for i,j in zip(m,seeds[key])]).T
   print(rx,ry,'center shifts',max(abs(u-px)),max(abs(v-py)),'R2',quality(10**(l+(u-o)/s),z-v,K))
 with open('ben_markers.csv','w',newline='',encoding='utf-8')as fp:
  w=csv.writer(fp);w.writerow(['panel','column','row','displayed_x_nM','height_px']);w.writerows(data)
if __name__=='__main__':main()
