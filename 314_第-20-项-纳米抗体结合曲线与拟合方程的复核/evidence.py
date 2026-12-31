from spr import *
from itertools import groupby,combinations
import json,csv
def markers(pdf):
 ops=PdfReader(pdf).pages[3].get_contents().operations
 M=np.eye(3);stack=[];p=[]
 for ar,op in ops:
  if op==b'q':stack.append(M)
  if op==b'Q':M=stack.pop()
  if op==b'cm':
   a,b,c,d,e,f=map(float,ar)
   M=M@np.array([[a,c,e],[b,d,f],[0,0,1]])
  if op==b'm':p=[]
  if op in (b'm',b'c',b'l'):
   x,y,v=M@(*map(float,ar[-2:]),1);p.append([x,y])
  if op==b'f' and len(p)>=4:
   z=np.array(p);x,y=(z.max(0)+z.min(0))/2
   if 285<x<355 and 380<y<728:yield x,y,*np.ptp(z,axis=0)
  if op in (b'S',b's',b'f',b'f*',b'n',b'B',b'b'):p=[]
def axis(v,it,j,first,step):
 return np.polyfit(first+np.arange(len(it))*step,[v[i][0][0,j]for i in it],1)
sc={'1':(355,361,3,50),'5':(338,344,4,10),'6':(311,317,3,50),'7':(288,294,4,10),'13':(270,276,5,10)}
def centers(v,points,n):
 x,y,h,t=sc[n]
 a,b=axis(v,range(x,x+5),0,-2,1)
 c,d=axis(v,range(y,y+h),1,0,t)
 return [(10**((u-b)/a),(w-d)/c,u,w,a,c) for u,w,_,_ in points if d-5<w<d+51]
def tracks(v,data,tags,n):
 _,__,x,y,x0,dx,y0,dy,i,j,_=config[n]
 a,b=axis(v,x,0,x0,dx);c,d=axis(v,y,1,y0,dy)
 groups=[np.vstack([p for p,_,_ in g])for k,g in groupby(v[i:j],key=lambda r:r[1])][::-1]
 assert len(groups)==len(tags[n])
 idx=1
 for r,((label,cols),g)in enumerate(zip(tags[n],groups)):
  x=(g[:,0]-b)/a;y=(g[:,1]-d)/c
  t=data[n][:,0];z=data[n][:,idx:idx+len(cols)]
  assert np.isfinite(z).all()
  idx+=len(cols)
  yield r,label,cols,x,y,t,z
