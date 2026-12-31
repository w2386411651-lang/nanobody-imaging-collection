"""Post hoc sensitivity to retaining the full acquisition span and to the no-transition alternative."""
from strict import *
def line(x,y):
 u=(x-x[0])/np.ptp(x);X=np.c_[1-u,u]
 a,b=y.T;r=b/a
 def go(d):
  P=np.r_[np.c_[(r*(1-d))[:,None]*X,-X],np.c_[-(r*(1+d))[:,None]*X,X]]
  A=np.kron(np.eye(2),X)
  B=np.r_[a,b]
  return linprog(np.zeros(4),np.vstack([P,A,-A]),np.r_[np.zeros(2*len(a)),B*(1+d),-B*(1-d)],bounds=(1e-7,None),method='highs')
 lo,hi=0.,.9
 for _ in range(18):
  m=(lo+hi)/2
  if go(m).success:hi=m
  else:lo=m
 b=go(hi+1e-6);assert b.success
 f=X@b.x.reshape(2,2).T
 return [max(np.max(abs(f/y-1)),max(abs(f[:,1]/f[:,0]/r-1))),*b.x]
def go():
 D=[];M=[];W=[]
 for v in read('reference'):
  i=int(v['id']);g,x,y,*_=obs(i)
  if i%10==0:print(i,flush=True)
  D.append([i,g,v['tol'],*line(x,y)])
  x,a,b,r=z['r'+str(i)];y=np.c_[a/a.mean(),b/b.mean()];rat=y[:,1]/y[:,0]
  q=fit(x,y);t,k,H=q[:3]
  M.append([i,g,*q])
  for name,cap in [('main',None),('narrow',(.25,2))]:
   ds=[.01]
   if i in (10,85):
    lo,hi=0.,.9
    for _ in range(17):
     d=(lo+hi)/2
     s=solve(*stricter(x,y,rat,t,H,d,'C',cap),1)
     assert s.status in (0,2)
     if s.success:hi=d
     else:lo=d
    ds.append(hi+1e-5)
   for d in ds:
    for side,s in [('low',-1),('high',1)]:
     w=endpoint(x,y,rat,t,H,d,'C',s,cap)
     W.append([i,g,name,side,H,d,*w])
     if i in (10,85)or w[0]=='failed':print(i,name,d,side,w[:5],flush=True)
 save('lines','id group tol max_error a b c d',D)
 save('fullfit','id group t k H e330 e350 eratio tol edge success concur failed a b c d e f g h',M)
 save('fullwindow','id group limits side H tol status iter mid ratio_error intensity_error a b c d e f g h',W)
 print('no transition:',sum(v[3]<=.01 for v in D),sum(v[3]<=float(v[2])for v in D))
 for k in ('main','narrow'):
  print(k,sum(v[2]==k and v[5]==.01 and v[6]=='ok'for v in W))
if __name__=='__main__':go()
