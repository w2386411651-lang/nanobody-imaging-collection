"""Bounds conditional on H via a normalized linear program."""
from reference import *
from scipy.optimize import linprog
from math import log
def sets(mode,n):
 if mode in ['C','F']:return [np.arange(n),np.arange(n)]
 return [np.rint(np.linspace(0,n-1,2 if mode=='A' else 4)).astype(int),np.array([],int)]
def lp(x,y,r,t,H,d,mode):
 # same rows for both ends, last unknown w, common denominator (1-w)*a + w*b
 A=mats(x,t,H)
 a=A[:,:2].sum(axis=1);b=A[:,2:].sum(axis=1)
 c=np.zeros(len(x))
 # lo ratio <= I350 / I330 <= hi ratio
 P=[np.column_stack((r[:,None]*(1-d)*A,-A,c)),np.column_stack((-r[:,None]*(1+d)*A,A,c))]
 Q=[c,c]
 for j,idx in enumerate(sets(mode,len(x))):
  if len(idx)==0:continue
  for s in (-1,1):
   B=np.zeros((len(idx),9))
   B[:,j*4:j*4+4]=s*A[idx]
   h=s*y[idx,j]*(1+s*d)
   B[:,8]=h*(a[idx]-b[idx])
   P.append(B);Q.append(h*a[idx])
 # each pure baseline at endpoints >= 1e-7
 B=np.zeros((8,9));B[:,:8]=-np.eye(8);p=np.array([1.,1.,0.,0.]*2)
 B[:,8]=1e-7*(1-2*p)
 P.append(B);Q.append(-p*1e-7)
 wlo,whi=expit(H*(t-x[[ -1,0]])/((K+x[[-1,0]])*(K+t)))
 return np.vstack(P),np.concatenate(Q),[(0,None)]*8+[(wlo,whi)]
def solve(P,Q,bd,s):
 obj=np.zeros(9);obj[-1]=s
 for method in ('highs-ds','highs-ipm'):
  sol=linprog(obj,P,Q,bounds=bd,method=method,options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-10})
  if sol.status in (0,2):break
 return sol
def validate(x,y,r,H,mode,t,p):
 f=mats(x,t,H)@np.array(p).reshape(2,4).T
 er=max(abs(f[:,1]/f[:,0]/r-1))
 ea=max([max(abs(f[ids,j]/y[ids,j]-1)) for j,ids in enumerate(sets(mode,len(x))) if len(ids)])
 return er,ea
def one(x,y,r,ref,H,d,mode,s):
 t=ref
 for it in range(7):
  ds=d-[0,2e-7,2e-6,2e-5,5e-5,1e-4,.0002][it]
  P,Q,bd=lp(x,y,r,t,H,ds,mode)
  sol=solve(P,Q,bd,s)
  if sol.status==2 and not it:return ['empty']+['']*13
  if not sol.success:continue
  w=sol.x[-1]
  if not 0<w<1:
   t=t+.75*((x[0] if w>=1 else x[-1])-t);continue
  T=1/(1/(K+t)+(log(w)-log(1-w))/H)-K
  T=np.clip(T,x[0],x[-1])
  p=sol.x[:8]/np.array([1-w,1-w,w,w]*2)
  er,ea=validate(x,y,r,H,mode,T,p)
  if max(er,ea)<=d+1e-9 and min(p)>0:
   return ['ok',it,ds,T,er,ea,*p]
  t=T
 return ['failed']+['']*13
def run():
 D=[];G=[]
 for v in read('reference'):
  i=int(v['id']);g,x,y,a,r,rr=obs(i);ref,H,tol=map(float,[v['t'],v['H'],v['tol']])
  for mode in 'ABCOF':
   d=tol if mode!='F'else .01
   ratio=rr if mode=='O'else y[:,1]/y[:,0]
   pair=[]
   for side,s in [('low',-1),('high',1)]:
    ans=one(x,y,ratio,ref,H,d,mode,s)
    D.append([i,g,mode,side,H,d,*ans])
    pair.append(ans)
   l,h=pair;ok=l[0]==h[0]=='ok'
   status='ok'if ok else ('empty'if l[0]==h[0]=='empty'else 'failed')
   G.append([i,g,mode,d,v['edge'],status,l[3],h[3],h[3]-l[3]if ok else ''])
   if status=='failed' or (status=='empty'and mode in 'ABC'):print(i,mode,l[:6],h[:6],flush=True)
  if i%10==0:print(i,flush=True)
 save('witness','id group mode side H tol status iter solved_tol mid ratio_error intensity_error a b c d e f g h',D)
 save('ranges','id group mode tol edge status low high width',G)
 for m in 'ABCOF':
  u=np.array([v[-1] for v in G if v[2]==m and v[5]=='ok'])
  print(m,len(u),np.quantile(u,[0,.5,1]) if len(u) else '-',sum(u>=2))
if __name__=='__main__':run()
