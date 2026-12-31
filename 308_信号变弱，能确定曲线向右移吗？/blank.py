"""Pin each blank at its own two-well mean, even after perturbation."""
from direction import *
def zero(c):return (c.low[0]+c.high[0])/2
def prep(c,e):
 D=c.span-2*e
 low=[Z]+[x-zero(c)+2*e for x in c.low[1:]]
 high=[Z]+[x-zero(c)-2*e for x in c.high[1:]]
 floor=max([Z]+[-h/D for h in high[1:]]+[(l-h)/(2*D)for i,l in enumerate(low)for j,h in enumerate(high)if 0<i<=j])
 return Curve(c.x,c.row,low,high,D,floor)
def result(a,b,r,fixed):
 d=max(a.floor,b.floor)
 lo,hi=bounds(a,b,r)
 ln=[(d,Z,())]
 for i,j in lo:
  if i*j:
   x=a.low[i]/a.span;y=-b.high[j]/b.span
   ln.append((x,y-x,()))
 for i,j in hi:
  if i*j:
   x=-a.high[i]/a.span;y=b.low[j]/b.span
   ln.append((x,y-x,()))
 h=hull(ln)
 if fixed:L=R=b.span/(a.span+b.span)
 else:L=b.span/(2*a.span+b.span);R=2*b.span/(a.span+2*b.span)
 d=minimum(h,L,R,False)[0]
 for c,m,_ in ln:
  if m>0:R=min(R,(d-c)/m)
  elif m<0:L=max(L,(d-c)/m)
  else:assert c<=d
 assert L<=R
 t=(L+R)/2
 return d,t*a.span/(b.span*(1-t))
def witness0(a,b,r,h,d):
 points=[]
 for c,f,beta,side in ((a,O,O,'B'),(b,r,h,'C')):
  for i,x in enumerate(c.x):
   points.append((x/f,beta*(c.low[i]-d*c.span)if i else Z,beta*(c.high[i]+d*c.span)if i else Z,side,c.row[i]))
 out=[]
 for x,l,u,side,i in sorted(points):
  v=max(z for y,z,*_ in points if y<=x)
  assert v<=u and v>=0
  out.append([str(x),side,i,str(v)])
 return dict(beta=str(h),d=str(d),points=out)
def calc(p,e):
 P=[(prep(a,e),prep(b,e))for a,b in p]
 cache={};raw=[]
 U=min(b.x[-1]/(2*G*a.x[1])for a,b in p)
 for l,u,r in cells(p):
  if e:
   if r==1:pass
   elif l<1 or not u or l*G>=min(U,u/G):continue
   else:r=(l*G+min(U,u/G))/2
  for fixed in ((False,True)if e else (False,)):
   v=[]
   for j,(a,b) in enumerate(P):
    key=(j,fixed,tuple(tuple(m)for m in bounds(a,b,r)))
    if key not in cache:cache[key]=result(a,b,r,fixed)
    v.append(cache[key])
   raw.append((l,u,r,fixed,max(d for d,h in v),v))
 if not e:
  gr=[(l,u,r,(d,0))for l,u,r,fixed,d,v in raw]
  return ranges(gr,(F(3,20),0))
 out={}
 for fixed in (False,True):
  for orient in ('right','null'):
   d,r,v=min((d,r,v)for l,u,r,f, d,v in raw if f==fixed and ((r>1)==(orient=='right')))
   out[('one_'if fixed else 'two_')+orient]=dict(safe=str(d),r=str(r),blocks=[witness0(a,b,r,h,d0)for (a,b),(d0,h)in zip(P,v)])
 return out
def main():
 assert __debug__
 data=load()[0];cert={};out=[]
 for k in ORDER[:6]:
  p=blocks(data,k)
  z=calc(p,E);reg=calc(p,Z)
  limit,j,i=max((min((a.low[i]-zero(a)-2*E-h*(b.high[i]-zero(b)+2*E))/(a.span+2*E+h*(b.span+2*E))for h in (O/2,F(2))),j,i)for j,(a,b)in enumerate(p)for i in range(1,len(a.x)))
  fields={n:percent(F(obj['safe']))for n,obj in z.items()}
  out.append(dict(group=k,**fields,exclude_below_pct=percent(max(Z,limit)),r_right=float(F(z['two_right']['r'])),nominal_d15=show(reg)))
  cert[k]=dict(examples=z,nominal=reg,excl=str(limit),block=j+1,index=i)
  print(k,fields,flush=True)
 dump('blank.json',cert);save('blank.csv',out)
if __name__=='__main__':main()
