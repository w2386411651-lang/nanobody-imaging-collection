"""Read the published Fig. 1 image; no biological parameters are inferred."""
import sys,os
sys.path.insert(0,os.path.abspath('../../.research-deps'))
from pathlib import Path
from pypdf import PdfReader
import hashlib,csv
import numpy as np
src=Path(sys.argv[1]) if len(sys.argv)>1 else Path('source/PMC13843613.1.pdf')
assert hashlib.sha256(src.read_bytes()).hexdigest()=='61965e311ba14f018c113165c6a7849c0ddd6cfabe320b161eba1beb2459e787'
im=PdfReader(src).pages[6].images[0].image
assert im.size==(2083,589) and im.mode=='L'
a=np.asarray(im,dtype=float)
# x-origin; y-zero row; pixels/decade; first log; label cutoff; x-span; marker x.
cfg={
 'ben_A':(89.25,493.75,138.8,-2,335,99,496,[89,145,186,211,228,283,325,349,367,422,506]),
 'ben_B':(813.5,490.,113.1,-3,1068,868,1302,[814,927,972,1006,1026,1040,1085,1119,1139,1153,1198,1266,1311]),
 'ben_C':(1523.75,486.25,150.,-3,1777,1562,2025,[1524,1674,1734,1779,1806,1824,1884,1929,1956,1974,2034])
}
def scan(key,cut=210,r=8):
 x0,y0,s,l,stop,L,H,m=cfg[key]
 for x in range(L,H+1):
  if min(abs(x-i)for i in m)<=r:continue
  top=225 if x<=stop else 140
  q=np.flatnonzero(a[top:int(y0)-3,x]<cut)+top
  if not (1<=len(q)<=5 and q[-1]-q[0]+1==len(q)) or q[-1]>=int(y0)-4:continue
  if np.min(a[q,x])>150:continue
  ctr=np.average(q,weights=255-a[q,x])
  yield x-x0,y0-ctr,len(q)
def cross(x,y,s,e):
  def cr(a,b,c,d):return ((b-a)/(c-a))*((d-c)/(d-b))
  x=10**(x/s);r=10**(e/s)
  xa=x[0]*r;xb=(x/r)[:,None];xc=(x*r)[None,:];xd=x[-1]/r
  ya=y[0]-e;yb=(y+e)[:,None];yc=(y-e)[None,:];yd=y[-1]+e
  mask=(xa<xb)&(xb*r*r<xc/r/r)&(xc<xd)&(ya+2*e<yb-2*e)&(yb<yc)&(yc+2*e<yd-2*e)
  with np.errstate(divide='ignore',invalid='ignore'):
   rx=cr(xa,xb,xc,xd);ry=cr(ya,yb,yc,yd)
   diff=np.where(mask,rx-ry,-np.inf)
   i,j=np.unravel_index(diff.argmax(),diff.shape)
  return i,j,rx[i,j],ry[i,j],diff[i,j]
from scipy.optimize import linprog
def fitbox(x,y,s,e,ds=0.5,free=True):
 center=np.mean([x.min(),x.max()])
 x=x-center
 # Union boxes for horizontal uncertainty and scale.
 xmin=10**np.minimum((x-e)/(s-ds),(x-e)/(s+ds))
 xmax=10**np.maximum((x+e)/(s-ds),(x+e)/(s+ds))
 assert x[0]+e<x[-1]-e and y[0]+e<y[-1]-e
 yl=y-e;yh=y+e
 A=np.vstack((np.stack([xmin,xmin*0+1,-yh],axis=1),np.stack([-xmax,xmax*0-1,yl],axis=1)))
 b=np.r_[yh*xmin,-yl*xmax]
 sol=linprog([0,0,0],A_ub=A,b_ub=b,bounds=[(None,None),(None,None)if free else (0,0),(0,None)],options={'primal_feasibility_tolerance':1e-9})
 if sol.status==2:return False
 if not sol.success:raise RuntimeError(sol.message)
 assert (A@sol.x-b).max()<1e-5
 return True
def threshold(x,y,s,ds=0.5,free=True):
 lo=0;hi=40
 for _ in range(20):
  e=(lo+hi)*.5
  if fitbox(x,y,s,e,ds,free):hi=e
  else:lo=e
 return hi
def calibrate(key):
 o,z,s,l,*_=cfg[key]
 tick=[]
 for i in range(dict(ben_A=5,ben_B=6,ben_C=4)[key]):
  col=int(o+s*i)
  tick.append(col+np.average(np.arange(-4,5),weights=255-a[int(z)+8,col-4:col+5]))
 row=int(z)
 axis=row+np.average(np.arange(-4,5),weights=255-a[row-4:row+5,int(o)+310])
 assert abs(axis-z)<.01 and abs((tick[-1]-tick[0])/(len(tick)-1)-s)<.04
 assert np.max(np.abs(np.array(tick)-o-s*np.arange(len(tick))))<.5
 print(key,'tick centers',np.round(tick,3),'zero',round(axis,3))
def main():
 records=[]
 for key,(o,z,s,l,*_)in cfg.items():
  calibrate(key)
  x,y,t=np.array(list(scan(key))).T
  assert np.all(np.diff(x)>0) and len(x)==dict(ben_A=245,ben_B=254,ben_C=311)[key]
  records.extend((key,round(u,4),round(w,8))for u,w in zip(x,y))
  print('points',len(x),'span',x[0],x[-1],'ink',np.quantile(t,[.5,.95,1]))
  i=y.argmax()
  print('peak and endpoint',x[i]+o,y[i],x[-1]+o,y[-1],'drop',y[i]-y[-1])
  print('threshold fixed-zero, free-zero, free-zero expanded scale',np.round([threshold(x,y,s,ds,f)for ds,f in [(0,False),(0,True),(.5,True)]],5))
  for e in [2.,2.5]:
   i,j,rx,ry,delta=cross(x,y,s-.5,e)
   assert delta>0
   print('cross',e,'source columns',x[[0,i,j,-1]]+o,'y',np.round(y[[0,i,j,-1]],5),'min X, max Y',rx,ry)
  robust=[]
  for cut in [150,180,210,235]:
   for rad in [8,10,12]:
    xx,yy,_=np.array(list(scan(key,cut,rad))).T
    robust.append([cross(xx,yy,s-.5,e)[-1]for e in [2.,2.5]])
    assert not fitbox(xx,yy,s,2.,.5)
  print('worst four-point gaps for 12 masks',np.min(robust,axis=0))
  assert min(u for u,v in robust)>0
  if key=='ben_C':
   assert fitbox(x,y,s,3.,0)
   xx,yy,_=np.array(list(scan(key,235,12))).T
   assert fitbox(xx,yy,s,2.5,.5) and fitbox(xx,yy,s,3.,0)
 with open('ben.csv','w',newline='',encoding='utf-8')as fp:
  w=csv.writer(fp);w.writerow(['panel','x','y']);w.writerows(records)
if __name__=='__main__':main()
