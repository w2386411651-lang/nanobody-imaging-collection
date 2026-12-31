"""Conditional lower bounds from entire pixel spans instead of fitted centers."""
from common import *
def rep(g,a=4658.5,b=3615.,k=150,q=2,base=0):
 l1,h1,l2,h2=g
 c=math.sqrt(2*q/3);u=k/(a-b)
 A=u*(a-(l1+h1)/2-c*(h1-l1)/2)
 B=u*(a-(l2+h2)/2+c*(h2-l2)/2)
 return A-B,A-(3*u*(a-l2)-2*base)
def bound(p,g,e=2):
 l1,h1,l2,h2=g;ys=[]
 for x,y in corners(e):
  a=Y[p]+x;b=3617+y;v=K[p]/(a-b)
  ys.append([v*(l2-h1),v*(a-h1),v*(a-l2),(a-h1)/(a-l2)])
 z,lo,_,ratio=map(min,zip(*ys))
 return z,z/2,lo,max(t[2]for t in ys),ratio
def summary():
 rows=[];checks=[];trip=[]
 for p,j,k in [('G',5,1),('G',6,1),('G',7,2),('G',8,2),('I',1,2),('I',2,2),('I',3,2),('I',4,2),('I',5,2)]:
  g=groupgap(p,j,k)
  rows.append((p,j,*g,*bound(p,g)))
 emit('contrasts','panel pos Lfirst Llast Bfirst Blast gap half_gap light_min dark_max scale_ratio',rows)
 strips=read('source/strip')
 for r in strips:
  d,h,n=[int(r[k])for k in ['width','cutoff','support']]
  for e in (0,2,5,10):
   g=[int(r[k])+s*e for k,s in zip(('Lfirst','Llast','Bfirst','Blast'),[-1,1,-1,1])]
   checks.append((d,h,n,e,*bound('G',g,e)))
   if e==2:
    for q in [2,3]:
     C=[rep(g,4656.5+i,3617+j,q=q)for i,j in corners(2)]
     for base in (0,-5,-10):
      w=min(rep(g,4656.5+i,3617+j,q=q,base=base)[1] for i,j in corners(2))
      trip.append((d,h,n,q,base,min(c[0]for c in C),w))
 emit('sensitivity','width cutoff support px gap half_gap light_min dark_max scale_ratio',checks)
 emit('replicates','width cutoff support divisor background both_sd light_sd_only',trip)
if __name__=='__main__':summary()
