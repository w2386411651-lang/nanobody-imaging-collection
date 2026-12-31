"""First sign change under symmetric interval extension. Grid signs are exact."""
from bounds import *
def div(x,y):
 u,r=divmod(x,y)
 assert r==0
 return u
def parts(i):
 h=deltas[i];d=h['sy'];u=div(div(h['sy2'],d)-d,2)
 return u,u+d,div(h[A+'_xy'],d),div(h[B+'_xy'],d)
data={i:parts(i)for i in J}
def worst(v,m,r):
 # All entries in scaled integer units. Choose the adverse end of the interval.
 c,e=a,b;u=F[B][3]-F[A][3];w=F[B][4]-F[A][4]
 for i in v:
  t,z,x,h=data[i]
  dx=n*x-F[A][0];dh=n*h-F[B][0]
  s=cmp(dx,dh,p,q)if m=='r'else sign(x-h)
  f=min(t,z)-r if s>0 else max(t,z)+r if s<0 else t
  c+=(f-t)*dx;e+=(f-t)*dh
  u+=abs(f-h)-abs(f-x)-abs(t-h)+abs(t-x)
  w+=2*(f-t)*(x-h)
 return cmp(c,e,p,q)if m=='r'else sign(u if m=='mae'else w)
def run():
 rows=[]
 for k,v in I.items():
  for m in ['r','mae','rmse']:
   L=0;H=10*S
   assert worst(v,m,L)==1
   if worst(v,m,H)>0 and m=='mae'and worst(v,m,1000*S)>0:
    assert all(max(abs(t-h),abs(t-x))<1000*S for i in v for t,z,x,h in [parts(i)])
    rows.append([k,m,'never','','','',''])
    continue
   while worst(v,m,H)>0:H*=2
   while H-L>1:
    mid=(L+H)//2
    if worst(v,m,mid)>0:L=mid
    else:H=mid
   h=H
   while worst(v,m,h)==0:
    h+=1;assert h<=H+2
   assert worst(v,m,L)==1 and worst(v,m,h)<0
   l0=L//(S//1000000)*(S//1000000)
   h0=(h+S//1000000-1)//(S//1000000)*(S//1000000)
   rows.append([k,m,num(D(H)/S),L,h,f'{D(l0)/S:.6f}',f'{D(h0)/S:.6f}'])
 save('radius','scope metric tie_approx lo_units hi_units positive_at negative_at',rows)
 print('Exact bracketing for extra interval width, in units of 1/scale degrees.')
if __name__=='__main__':run()
