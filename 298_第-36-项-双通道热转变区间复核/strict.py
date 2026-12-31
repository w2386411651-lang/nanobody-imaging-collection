"""Strict interior witnesses; added endpoint limits and fixed tolerances."""
from bounds import *
def stricter(x,y,r,t,H,d,mode,cap):
 P,Q,b=lp(x,y,r,t,H,d,mode)
 if cap:
  low,hi=cap
  P[-8:,-1]*=low/1e-7;Q[-8:]*=low/1e-7
  P=np.vstack([P,-P[-8:]])
  P[-8:,-1]*=hi/low
  Q=np.r_[Q,-Q[-8:]*hi/low]
 return P,Q,b
def endpoint(x,y,r,ref,H,d,mode,s,cap):
 t=ref
 for it,dm in enumerate([1e-8,1e-7,1e-6,2e-5,.0001,.001]):
  P,Q,b=stricter(x,y,r,t,H,d-dm,mode,cap)
  if cap:
   # modest rounding margin inside optional baseline limits
   P,Q,b=stricter(x,y,r,t,H,d-dm,mode,(cap[0]+dm,cap[1]-dm))
  sol=solve(P,Q,b,s)
  if sol.status==2:
   raw=solve(*stricter(x,y,r,t,H,d,mode,cap),s)
   if raw.status==2:return ['empty']+['']*12
   continue
  if not sol.success:continue
  w=sol.x[-1]
  if not 0<w<1:
   t=t+.8*((x[0]if w>=1 else x[-1])-t);continue
  T=np.clip(1/(1/(K+t)+(log(w)-log(1-w))/H)-K,x[0],x[-1])
  p=sol.x[:8]/np.array([1-w,1-w,w,w]*2)
  er,ea=validate(x,y,r,H,mode,T,p)
  if max(er,ea)<d-1e-10 and min(p)>0 and (not cap or (min(p)>cap[0]and max(p)<cap[1])):
   return ['ok',it,T,er,ea,*p]
  t=T
 return ['failed']+['']*12
def run():
 D=[];G=[]
 for v in read('reference'):
  i=int(v['id']);g,x,y,a,r,rr=obs(i);ref,H,tol=map(float,[v['t'],v['H'],v['tol']])
  for name,cap in [('main',None),('wide',(.1,3)),('narrow',(.25,2))]:
   for mode in ('ABCOFE'if not cap else 'BCFE'):
    d=tol if mode not in 'FE' else .01
    ratio=rr if mode=='O'else y[:,1]/y[:,0]
    pair=[]
    for side,s in [('low',-1),('high',1)]:
     ans=endpoint(x,y,ratio,ref,H,d,mode,s,cap)
     D.append([i,g,name,mode,side,H,d,*ans])
     pair.append(ans)
    l,h=pair;ok=l[0]==h[0]=='ok'
    status='ok'if ok else ('empty'if l[0]==h[0]=='empty'else 'failed')
    G.append([i,g,name,mode,d,v['edge'],status,l[2],h[2],h[2]-l[2]if ok else ''])
    if status=='failed' or (status=='empty'and mode in 'ABC'and not cap):print(i,name,mode,l[:5],h[:5],flush=True)
  if i%10==0:print(i,flush=True)
 save('strict','id group limits mode side H tol status iter mid ratio_error intensity_error a b c d e f g h',D)
 save('widths','id group limits mode tol edge status low high width',G)
 for k,m in dict.fromkeys((v[2],v[3])for v in G):
  u=np.array([v[-1]for v in G if v[2:4]==[k,m]and v[6]=='ok'])
  print(k,m,len(u),np.quantile(u,[0,.5,1]) if len(u) else '-',sum(u>=2))
if __name__=='__main__':run()
