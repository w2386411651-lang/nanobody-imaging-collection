"""Find small infeasibility certificates and independently check them using decimal arithmetic."""
from geometry import *
from decimal import Decimal as D, getcontext
from itertools import combinations
getcontext().prec=60
def sparse(v,h):
 l,u,low,high=boxes(v,v['e'])
 z=np.r_[l,u]**h;t=np.r_[high,low];n=len(l)
 sign=np.repeat([1.,-1.],n)
 A=np.column_stack([np.ones(len(z)),z,t*(1-z)])*sign[:,None]
 A=np.column_stack([A,-np.ones(len(z))])
 b=t*sign
 r=linprog([0,0,0,1],A_ub=A,b_ub=b,bounds=[(None,None),(None,None),(0,1),(None,None)],options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 assert r.success and r.fun>0,(r.status,r.fun)
 support=np.where(abs(r.ineqlin.marginals)>1e-10)[0]
 return [[int(i%n),'U'if i<n else 'L']for i in support]
def test(v,h,items):
 # For each fixed power and only the stated endpoints, eliminate c by triple tests.
 h=D(str(h));s=D(str(v['decade']));e=D(str(v['e']));xx=D(str(max(v['x'])))
 def point(i,k):
  x=D(str(v['x'][i]))+(-e if k=='U'else e)
  y=D(str(v['y'][i]))+(e if k=='U'else -e)
  z=D(10)**((x-xx)*h/s)if s else (max(D(0),x)/xx)**h
  return z,y,k
 pts=sorted(point(i,k)for i,k in items)
 lo=D(0);hi=D('Infinity')
 for (x,y,k),(z,w,l)in combinations(pts,2):
  if k=='L'and l=='U'and x<=z and y>=w and(x<z or y>w):return 'pair'
 for (u,a,r),(w,b,s),(z,c,t)in combinations(pts,3):
  if not (u<w<z and r==t and r!=s):continue
  # ULU: (b-a)(z-u)(1+d*w) <= (c-a)(w-u)(1+d*z)
  sign=1 if r=='U'else -1
  P=sign*((b-a)*(z-u)-(c-a)*(w-u));Q=sign*((b-a)*(z-u)*w-(c-a)*(w-u)*z)
  if Q==0:
   if P>0:return 'triple'
  elif Q>0:hi=min(hi,-P/Q)
  else:lo=max(lo,-P/Q)
 if hi<=0 or lo>hi:
  return 'triple'if hi<=0 else 'quad'
 raise ArithmeticError((float(lo),float(hi),items))
def strict(v,h):
 # c normalized with denominator 1-c+c*x**h. Maximize the algebraic margin.
 l,u,low,high=boxes(v,v['e'])
 z=np.r_[l,u]**h;t=np.r_[high,low];n=len(l)
 sign=np.repeat([1.,-1.],n)
 A=np.column_stack([np.ones(len(z)),z,t*(1-z)])*sign[:,None]
 r=linprog([0,0,0,-1],A_ub=np.column_stack([A,np.ones(len(z))]),b_ub=t*sign,bounds=[(None,None),(None,None),(1e-9,1-1e-9),(None,None)],options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 assert r.success and r.x[-1]>0,(r.message,r.fun)
 a,b,c=map(lambda u:D(str(float(u))),r.x[:3]);d=1-c
 assert c>0 and d>0 and b*d>a*c
 s=D(str(v['decade']));e=D(str(v['e']));xx=D(str(max(v['x'])));height=D(str(v['height']));margin=D('Infinity')
 for x,y in zip(v['x'],v['y']):
  for sign in [-1,1]:
   X=D(str(x))+sign*e;Y=D(str(y))-sign*e
   Z=D(10)**((X-xx)*D(str(h))/s)if s else (max(D(0),X)/xx)**D(str(h))
   margin=min(margin,sign*((a+b*Z)/(d+c*Z)*height-Y))
 assert margin>0,margin
 return dict(h=float(h),a=float(a),b=float(b),c=float(c),min_margin=float(margin))
def main():
 data=json.loads(Path('coordinates.json').read_bytes());res=json.loads(Path('results.json').read_bytes())
 out=[];ws={}
 for n,v in data.items():
  r=res[n]
  for field in ['zero_one','free_one','double','half']:
   if r[field]:
    a,b,c,h,_=r[field];e=v['e']*{'double':2,'half':.5}.get(field,1)
    l,u,L,U=boxes(v,e)
    f=lambda x:(a+b*x**h)/(1-c+c*x**h)
    assert b*(1-c)>a*c and 1>c>0 and max((f(l)-U).max(),(L-f(u)).max())*v['height']<1e-4
  ws[n]={}
  if r['free_one']:ws[n]['unit']=strict(v,1.)
  if r['h']['status']=='order':
   i,j,margin=r['h']['pair']
   assert v['x'][i]+v['e']<v['x'][j]-v['e']and v['y'][i]-v['y'][j]>2*v['e']
   out.append(dict(panel=n,side='all',h='',failure='pair',endpoints=[[i,'L'],[j,'U']]))
   continue
  assert r['h']['status']=='fit'
  for side,(inside,external,par) in zip(['lo','hi'],r['h']['bounds']):
   a,b,c,p,_=par;l,u,L,U=boxes(v,v['e'])
   f=lambda x:(a+b*x**p)/(1-c+c*x**p)
   assert b*(1-c)>a*c and 1>c>0 and max((f(l)-U).max(),(L-f(u)).max())*v['height']<1e-4
   trial=round(inside+(.00025 if side=='lo'else -.00025),7) if external is not None else inside
   ws[n][side]=strict(v,trial)
   if external is None:continue
   h=round(inside+(-.0005 if side=='lo'else .0005),7)
   items=sparse(v,h)
   assert len(items)<=4
   out.append(dict(panel=n,side=side,h=h,failure=test(v,h,items),endpoints=items))
  if not r['free_one']:
   items=sparse(v,1.)
   out.append(dict(panel=n,side='unit',h=1.,failure=test(v,1.,items),endpoints=items))
  print(n,len(out),flush=True)
 Path('witnesses.json').write_text(json.dumps(ws,indent=1))
 Path('certificates.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__':main()
