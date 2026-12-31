"""Post-hoc sign and precision checks. All admissible rows are real triples."""
from globalfit import *
from itertools import product
def signed(k,b):
 w=get('certificates')[k+' '+str(b)];R=data()[k];m=make(R,b);x=R[-1][0]
 a,c=map(F,w['h']);l,h=[F(d)if d else None for d in w['K']]
 def S(z,y):return 1/(1+(-f(z/x).log()*f(y)).exp())
 L=S(l,a if l>x else c)
 u=F(float(L.lower())-1e-14)
 assert f(u)<L
 if h:
  H=S(h,c if h>x else a)
  v=F(float(H.upper())+1e-14)
  assert f(v)>H
 else:v=F(1)
 _,ds,_,_=m.evaluate(u,v,a,c);_,U,*_=m.directions(u,v,a,c)
 if k=='Kc3':
  assert ds>0 and v==1 and u>0
  return dict(conclusion='limit_only',derivative=str(ds))
 else:
  L=inner(U,m.mu);assert L<0 and v<1
  return dict(conclusion='negative_mean_amplitude',numerator=str(L))
def perturbed(R,sign,split):
 c=encode(R,8);T=powers(R);i=T.index(max(T))
 assert all(T)
 e=A.pi()/256;it=iter(sign);z=[]
 for j,v in enumerate(decode(c,False)):
  if j==i:z.append(v);continue
  s=next(it)
  if split:
   t,n=s;phase=t*e/n+A(0,(e/n).upper())
  else:phase=s*e*999/1000
  a,b=phase.sin_cos()
  z.append(v*acb(b,a))
 return Profile(R,z)
def bound(k,sgn,split):
 m=perturbed(data()[k],sgn,split)
 seed0=get('seeds')[k]['file']
 if not split:
  from seeds import seed,prepare,np
  x,mu,_=prepare(m.R);v=np.array([complex(z)for z in m.Z]);seed0=seed(x,mu,(v[:,None]*v.conj()).real)
 ans=solve(m,seed0,tol=.00015 if k=='U3' else .0001,maxnodes=50000)
 m.grid.cache_clear()
 return ans
if __name__=='__main__':
 out={k+' '+str(b):signed(k,b)for k in ['Kc3','Kb3']for b in ['raw','common',8,12,16]}
 out['X7']=[]
 for s in [1,-1]:
  sg=[s,s,-s,-s,-s,-s]
  r=bound('X7',sg,False);print('X7',sg,r,flush=True)
  out['X7'].append(dict(sign=sg,**r))
 assert F(out['X7'][1]['K'][0])/F(out['X7'][0]['K'][1])>F(101,100)
 cells=[dict(sign=sg,**bound('U3',sg,True)) for sg in product(*[[(t,n)for t in range(1-n,n,2)]for n in [1,1,4,8]])]
 lo=min(t['K'][0] for t in cells);hi=max(t['K'][1]for t in cells)
 print('U3',lo,hi,hi/lo,flush=True)
 out['U3']=dict(cells=cells,K=[lo,hi],passed=F(hi)/F(lo)<=F(101,100))
 dump('diagnosis',out)
