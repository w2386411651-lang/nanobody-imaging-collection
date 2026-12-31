"""Continuous exclusion via chord/tangent minorants interpolated in Bernstein form."""
from model import *
from concurrent.futures import ProcessPoolExecutor
import time
def envelope(C,ix,sign,cut,a,b):
 # sign=-1: exclude m <= cut; sign=+1: swap states, exclude m >= cut.
 x=C.x[ix%C.n];V=C.V[ix];z=C.C[ix]
 d=-sign*C.h*(x-cut)/((x+K)*(cut+K))
 # p(h)=logistic(d*h). At both endpoints return lower linear envelopes for all columns.
 pc=expit(d*((a+b)/2));g=d*pc*expit(-d*((a+b)/2))
 D=[]
 for h in [a,b]:
  p=expit(d*h);q=expit(-d*h);tp=pc+g*(h-(a+b)/2);tq=expit(-d*((a+b)/2))-g*(h-(a+b)/2)
  def lower(v,f,t):
   return v*np.where(v>=0,np.minimum(f,t)[:,None],np.maximum(f,t)[:,None])
  D.append(np.column_stack([lower(V,q,tq),lower(V,p,tp),lower(z[:,None],p,tp),z]))
 return D
def certify(C,ix,sign,cut,a,b):
 # Dual: two nonnegative weight vectors. Require both boundary blocks and the cross terms >=0.
 A,B=envelope(C,ix,sign,cut,a,b)
 # scale each column. Use relative margins in addition to an absolute margin on all nontrivial columns.
 scale=np.maximum(np.max(abs(A),axis=0),np.max(abs(B),axis=0))
 scale[scale==0]=1.
 A=A/scale;B=B/scale
 # no rounding budget needed for identically zero elements
 A-=np.where(A!=0,1e-8+1e-7*abs(A),0)
 B-=np.where(B!=0,1e-8+1e-7*abs(B),0)
 Z=np.zeros_like(A)
 M=np.block([[A,Z,B],[Z,B,A]])
 # columns 9 and 19 enforce positive constant coefficients. The remaining columns must be nonnegative.
 c=np.zeros(30);c[9]=c[19]=-1.
 r=solve(c,M,np.ones(len(M)),(0,None))
 if not r.success:return None
 y=-r.ineqlin.marginals.reshape(2,-1)
 if np.any(y< -1e-8):return None
 y=np.maximum(y,0);y[y<max(1e-10,y.max()*1e-11)]=0
 A,B=envelope(C,ix,sign,cut,a,b)
 for j,(P,Q) in enumerate(((A,Z),(Z,B),(B,A))):
  v=y[0]@P+y[1]@Q;w=y[0]@abs(P)+y[1]@abs(Q)
  if np.any(v<1e-11*w)or (j<2 and v[-1]<=0):return None
 idx=np.flatnonzero(np.max(y,axis=0)>0)
 return [float(a),float(b),[[int(ix[k]),float(y[0,k]),float(y[1,k])]for k in idx]]
def toid(C,ix):return (ix//(2*C.n))*C.n+ix%C.n
def mix(C,o):
 seed=set(C.sel.tolist()+C.nine.tolist())
 for t in o:
  if t:seed.update(toid(C,np.array(t['active'],int)).tolist())
 return seed
def augment(C,pool,k,s,cut):
 # Find a near-optimal feasible endpoint with constraint generation.
 ids=np.array(sorted(pool))
 for _ in range(6):
  v=C.point(ids,k,s)
  if not v:break
  if v['full']<C.d-1.e-10:
   pool.update(toid(C,np.array(v['active'],int)).tolist())
   v['err']=v['full']
   return v
  x=C.x;u=(x-C.l)/(C.r-C.l);m=v['m']
  b=expit(C.h*k*(x-m)/((m+K)*(x+K)))
  z=np.array([(1-b)*(1-u),(1-b)*u,b*(1-u),b*u])
  A,B=np.array(v['coef']).reshape(2,4)@z;R=np.abs(np.array([A,B,B/A])/C.y-1)
  ids=np.union1d(ids,np.argsort(-R.ravel())[:10])
 # Add active constraints of the minimax feasibility problem at cut
 h=-s*C.h*k*(C.x-cut)/((C.x+K)*(cut+K));p=expit(h)
 P=np.c_[np.tile(expit(-h),6)[:,None]*C.V,np.tile(p,6)[:,None]*C.V,C.C*np.tile(p,6),-np.ones(len(C.C))]
 for _ in range(10):
  ix=C.rows(ids)
  r=solve([0.]*9+[1.],P[ix],-C.C[ix],[(0,None)]*9+[(-1,None)])
  if not r.success:break
  pool.update(toid(C,ix[r.ineqlin.marginals<-1e-9]).tolist())
  if r.x[9]>0:return None
  loss=P@r.x+C.C
  if np.max(loss)<1e-8:break
  ids=np.union1d(ids,toid(C,np.argsort(-loss)[:10]))
 return C.point(C.full,k,s)
def testside(C,I,v,s,pool,goal=.075,maxnodes=550):
 # A proof for a tighter cutoff also covers all subsequent weaker cutoffs.
 ext=C.l if s==-1 else C.r
 nodes=0;stack=[(.5,2.,0)];cert=[];undone=[]
 while stack:
  a,b,depth=stack.pop()
  if s*(ext-v['m'])<=goal:return dict(inner=v,outer=ext,parts=[],nodes=nodes,fail=[])
  cut=v['m']+s*goal;nodes+=1
  if nodes>maxnodes:undone.append([a,b]);continue
  ix=C.rows(np.array(sorted(pool)))
  found=certify(C,ix,s,cut,a,b)
  if found:
   cert.append([cut,*found]);continue
  k=(a+b)/2
  if depth>=3:
   if I=='full':
    alt=augment(C,pool,k,s,cut)
   else:alt=C.point(np.array(sorted(pool)),k,s)
   if alt and s*(alt['m']-v['m'])>0:
    v=alt
    if s*(ext-v['m'])<=goal:return dict(inner=v,outer=ext,parts=[],nodes=nodes,fail=[])
   cut=v['m']+s*goal
   ix=C.rows(np.array(sorted(pool)))
   found=certify(C,ix,s,cut,a,b)
   if found:
    cert.append([cut,*found]);continue
  if depth>=15:
   undone.append([a,b]);continue
  stack.extend([(k,b,depth+1),(a,k,depth+1)])
 return dict(inner=v,outer=ext if undone else v['m']+s*goal,parts=cert,nodes=nodes,fail=undone)
G=json.load(open('grid.json'))
def examine(arg):
 i,name=arg
 C=Case(i,name=='fixed')
 row=G[i-1];start=row[name]
 if not all(start):return None
 pool=mix(C,start) if name in ('full','fixed') else set(getattr(C,name).tolist())
 sides=[testside(C,'full'if name=='fixed'else name,v,s,pool)for v,s in zip(start,(-1,1))]
 data=dict(id=i,kind=name,sides=sides)
 path=Path('proofs')/(name+str(i)+'.json')
 path.write_text(json.dumps(data,separators=(',',':'),allow_nan=False),encoding='utf8')
 return (name,i,[(v['nodes'],len(v['fail']),round(v['outer'],3),round(v['inner']['m'],3))for v in sides])
if __name__=='__main__':
 Path('proofs').mkdir(exist_ok=True)
 args=[(i,kind)for kind in sys.argv[1:] for i in range(1,95) if not (Path('proofs')/(kind+str(i)+'.json')).exists()]
 with ProcessPoolExecutor(max_workers=6)as pool:
  for j,v in enumerate(pool.map(examine,args)):
   if v and (j%10==0 or any(s[1]for s in v[2])):print(j,v,flush=True)
