from readouts import *
def fit(rows,inv,pin,s):
 exact=isinstance(s,F)
 def pair(p):
  l,h=p if exact else map(float,p)
  return (1/h/s,s/l)if inv else (l/s,h*s)
 z={i:(*pair(x),*pair(y))for i,(x,y)in rows.items()}
 if pin:z[0]=(F(1),)*4 if exact else (1.,)*4
 low,high=0,None
 for xl,xh,yl,yh in z.values():
  for Xl,Xh,Yl,Yh in z.values():
   dx=xh-Xl; dy=yl-Yh
   if dx>0:low=max(low,dy/dx)
   elif dx<0:
    if high is None or dy/dx<high:high=dy/dx
   elif dy>0:return None
   if high is not None and (high<low or high<=0):return None
 b=max(1,low) if high is None or high>=1 else high
 a=(max(l-b*q for p,q,l,h in z.values())+min(h-b*p for p,q,l,h in z.values()))/2
 vals={}
 for i,(p,q,l,h)in z.items():
  x=(max(p,(l-a)/b)+min(q,(h-a)/b))/2;y=a+b*x
  if exact:assert p<=x<=q and l<=y<=h and b>0
  vals[i]=(1/x,1/y)if inv else (x,y)
 return dict(a=a,b=b,minimum_slope=low,maximum_slope=high,paired=vals)
def frontier(d,inv,pin):
 # integer mesh 1e-7. Recheck both sides exactly with rational arithmetic.
 n=10**7; left=n-1;right=2*n
 while right>left+1:
  m=(right+left)//2
  if fit(d,inv,pin,m/n):right=m
  else:left=m
 while right>n and fit(d,inv,pin,F(right-1,n)):right-=1
 while not fit(d,inv,pin,F(right,n)):right+=1
 assert right==n or not fit(d,inv,pin,F(right-1,n))
 return right/n
def curves():
 table={}
 for col in ('2','6'):
  sc=1 if col=='2'else 100
  d={int(r['id']):(box(r['R'+col],sc),box(r['H'+col],sc))for r in data('dual')}
  out=table[col]={}
  for inv in (False,True):
   for pin in (False,True):
    key=('inverse'if inv else 'line')+('_pinned'if pin else '')
    s=frontier(d,inv,pin)
    out[key]={'threshold':s,'fit':fit(d,inv,pin,F(str(s))),
              'at5':fit(d,inv,pin,F('1.05')),'at10':fit(d,inv,pin,F('1.10')),
              'loo':{i:frontier({j:v for j,v in d.items()if j!=i},inv,pin)for i in d},
              'no38':frontier({j:v for j,v in d.items()if j not in (3,8)},inv,pin)}
 return table
if __name__=='__main__':save('shapes',curves())
