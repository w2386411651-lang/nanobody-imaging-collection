"""Linear inequalities in s=1/K^h; optional shared unknown background b."""
from reader import *
from itertools import product
Z=F(0);O=F(1)
def rows(panel):return [(F(x),j,list(map(F,y)))for x,j,y in panel['rows']]
def expand(Q):
 vals=[v for _,_,y in Q for v in y]
 D=max(vals)-min(vals)
 assert D>0 and all(x>=0 for x,j,y in Q)
 return D,mean(Q[0][2])if Q[0][0]==0 else None
def compile6(*c):
 g=math.lcm(*(u.denominator for u in c))
 return tuple(u.numerator*(g//u.denominator)for u in c)
def solve_line(rows,d):
 # (A + d B)s + C + d D <= 0
 p,q=d.numerator,d.denominator
 l,v=0,1;r,w=0,0
 for a,b,c,e in rows:
  u=a*q+b*p;f=c*q+e*p
  if u==0:
   if f>0:return None
  elif u>0:
   if f>=0:return None
   if w==0 or -f*w<r*u:r,w=-f,u
  elif f*v>l*(-u):l,v=f,-u
  if w and l*w>r*v:return None
 return F(l,v),F(r,w)if w else None
def fixed(curves,H,h):
 # one list of (x, j, [values]) per labelled experiment
 tab=[]
 for i,Q in enumerate(curves):
  D,b=expand(Q)
  assert b!=None and Q[-1][0]>=2*Q[1][0]
  for x,j,y in Q[1:]:tab.append((i,1/x**h,min(y)-b,max(y)-b,D))
 assert min(Q[-1][0]for Q in curves)>=2*max(Q[1][0]for Q in curves)
 floor=max(-u/D for i,z,l,u,D in tab)
 al=[]
 for i,z,a,_,D in tab:
  for k,w,_,b,E in tab:
   f=O if i==k else H
   al.append(compile6(a-f*b,-D-f*E,a*z-f*b*w,-D*z-f*E*w))
 return lambda d:None if d<=floor else solve_line(al,d)
def ineq(Q,h,mode):
 # normalized by common D. Lower b lines and upper b lines are functions of s.
 D,b=expand(Q)
 X=[(1/x**h,[v/D for v in y])for x,j,y in Q if x]
 if mode=='rank':X=[(z,sorted(y))for z,y in X]
 if mode=='all':X=[(z,[max(y),min(y)])for z,y in X]
 assert len(set(len(y)for z,y in X))==1
 return X, None if b is None else b/D
def combo(X,mode):
 for i,(z,a)in enumerate(X):
  for j,(w,b)in enumerate(X):
   if i==j:continue
   K=[(a[0],b[1])]if mode=='all'else zip(a,b)
   for x,y in K:yield z,w,x,y
def pin(Q,h,mode,H):
 X,b=ineq(Q,h,mode)
 assert b is not None
 floor=b-min(min(y)for z,y in X)
 al=[compile6(x-y,-2,(x-b)*z-(y-b)*w,-z-w)for z,w,x,y in combo(X,mode)]
 for z,a in X:
  for w,c in X:
   x=max(a)-b;y=H*(min(c)-b)
   al.append(compile6(x-y,-1-H,x*z-y*w,-z-H*w))
 return lambda d:None if d<=floor else solve_line(al,d)
def movable(Q,h,mode,H=None):
 # With no cap, arbitrary matching. For mode=all finite H allowed as well.
 # b >= ((p_i-p_j-2d)s + p_i*z_i-p_j*z_j-d(z_i+z_j))/(z_i-z_j) for z_i>z_j
 assert mode=='all'or H is None
 X,b=ineq(Q,h,mode)
 low=[];hi=[]
 for z,w,x,y in combo(X,mode):
  u=z-w;assert u
  co=compile6(x-y,-2,x*z-y*w,-z-w,u)
  if u>0:low.append(co)
  else:hi.append(tuple(-q for q in co))
 if H is not None:
  assert H>1
  for z,y in X:hi.append(compile6(0,0,H*min(y)-max(y),H+1,H-1))
 cap=min(min(t)for z,t in X)
 def solve(d):
  p,q=d.numerator,d.denominator
  def turn(A):return [(a*q+b*p,c*q+e*p,f)for a,b,c,e,f in A]
  lo=turn(low);up=turn(hi)
  # strict b < min upper at all points
  v=cap+d
  up.append((0,v.numerator*q,v.denominator))
  # Upper envelope and lower envelope must cross or touch on s>0.
  l,m,r,n=0,1,0,0;lopen=True;ropen=False;u,w=1,1
  for _ in range(len(lo)*len(up)+3):
   a,b,c=lo[0];best=a*u+b*w
   for a1,b1,c1 in lo[1:]:
    t=a1*u+b1*w
    if t*c>best*c1:a,b,c,best=a1,b1,c1,t
   e,f,g=up[-1];best2=e*u+f*w;strict=True
   for e1,f1,g1 in up[:-1]:
    t=e1*u+f1*w
    if t*g<best2*g1:e,f,g,best2,strict=e1,f1,g1,t,False
   val=best*g-best2*c
   if val<0 or(val==0 and not strict):
    return F(u,w),F(best,w*c*q)
   sl=a*g-e*c;co=b*g-f*c
   if sl==0:return None
   if sl>0:
    r,n,ropen=-co,sl,strict
   else:l,m,lopen=co,-sl,strict
   if n and(l*n>r*m or(l*n==r*m and (lopen or ropen))):return None
   # The just-added cut excludes the previous trial. Choose an admissible endpoint.
   if sl<0 and not lopen:u,w=l,m
   elif sl>0 and not ropen:u,w=r,n
   elif n:u,w=l+r,m+n
   else:u,w=l+m,m
  raise ArithmeticError
 return solve
def boundary(f,n=38):
 if f(Z):return [Z,Z]
 l,r=0,1<<n
 assert f(O)
 while r-l>1:
  m=(l+r)//2
  if f(F(m,1<<n)):r=m
  else:l=m
 return [F(l,1<<n),F(r,1<<n)]
def decide(Q,h,H,d):
 fun=movable if H is None else pin
 v=[];bound=[];points=[]
 for mode in ['rank','file','all']:
  f=fun(Q,h,mode)if H is None else fun(Q,h,mode,H)
  l,r=boundary(f);bound.append((l,r));ans=f(d)
  v.append(int(bool(ans)));points.append(ans)
  assert bool(ans)==(d>=r)or l<d<r
 assert v==sorted(v,reverse=True)
 assert all(a[0]<=b[1]for a,b in zip(bound,bound[1:]))
 return dict(codes=''.join(map(str,v)),bounds=bound,points=points)
def external(P):
 src=sheet('10706','Figure2g-j')[0];out=[];cert=[]
 for no in range(5):
  if no==4:label='T27';ids=['C1','C2','C3']
  else:label=LAYOUT[no][0];ids=['T'+str(no+1)+str(i)for i in [1,2,3]]
  for style in ['base']+(['mean']if no<4 else[])+(['omitS15']if no==0 else[])+(['mass']if no==3 else[]):
   V=[]
   for i,key in enumerate(ids):
    g=[]
    for x,j,y in rows(P[key]):
     if style=='omitS15'and i==2 and j==15:y=y[1:]
     if style=='mean':y=[-src[col(LAYOUT[no][3]+4+i*6)+str(j)]]
     if style=='mass':x=src['F'+str(j)]
     g.append((x,j,y))
    V.append(sorted(g))
   for H,d in SET:
    for h in (1,2):
     codes='';bc=[];records=[]
     for group in [(0,1),(0,2),(1,2),(0,1,2)]:
      f=fixed([V[i]for i in group],H,h);interval=f(d)
      codes+=str(int(bool(interval)));l,r=boundary(f);bc.append(r)
      records.append(dict(group=group,interval=interval,bracket=[l,r]))
     assert max(bc[:3])<=bc[3]
     out.append([label,style,float(H),h,codes,*map(float,bc),float(bc[3]-max(bc[:3]))])
     cert.append(dict(name=label,mode=style,H=H,h=h,codes=codes,checks=records))
 write('labelled','group mode H h pass12_13_23_123 d12 d13 d23 d123 extra',out)
 dump('labelled',cert)
 print([(v[0],v[2],v[3],v[4],round(100*v[-1],3))for v in out if v[1]=='base'])
def run():
 P=get('panels')
 external(P)
 res={};out=[]
 for k,p in P.items():
  if k.startswith('C'):continue
  Q=rows(p)
  for h in (1,2):
   for H,d in ([*SET]if Q[0][0]==0 else [])+[(None,F(17,100))]:
    lab=f'{k} {H} {h}';w=decide(Q,h,H,d)
    res[lab]=dict(key=k,H=H,d=d,h=h,**w)
    r=[float(b[1])for b in w['bounds']]
    out.append([k,p['kind'],float(H)if H else 'free',h,float(d),w['codes'],*r,r[2]-r[0]])
  if k in ['U4','R2C3','P2_11']:print('done',k,flush=True)
 write('ordering','key kind H h d rank_file_any best file worst gap',out)
 dump('ordering',res)
 print(len(out),Counter((v[2],v[5])for v in out))
if __name__=='__main__':run()
