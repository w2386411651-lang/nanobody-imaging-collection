"""Independent subset optimization. Imported solver from study 23 proposes solutions only."""
from fractions import Fraction as F
import json,sys
from pathlib import Path
from itertools import combinations
from read_cftr import dump
import classic as cs
from classic import np,linprog,rf,negative_min,upper

def nonnegative(x,l,u):
 n=len(x);T=x[-1];scale=max(max(map(abs,u)),max(map(abs,l)))
 start=1 if x[0]==0 else 0
 z=np.array([float(q/T)for q in x[start:]])
 L=np.array([float(v/scale)for v in l]);U=np.array([float(v/scale)for v in u])
 P=list(np.r_[0.,np.geomspace(max(z[0]/4,1e-11),1.,48)])
 for _ in range(80):
  p=np.asarray(P)
  G=z[:,None]/(z[:,None]+(1.-z[:,None])*p)
  M=np.column_stack([np.ones(n),np.vstack([np.zeros((start,len(P))),G])])
  A=np.column_stack([np.vstack([M,-M]),-np.ones(2*n)])
  R=linprog(np.r_[np.zeros(M.shape[1]),1.],A_ub=A,b_ub=np.r_[U,-L],method='highs-ds',
   options={'presolve':False,'primal_feasibility_tolerance':1.e-10,'dual_feasibility_tolerance':1.e-10})
  if not R.success:raise ArithmeticError(R.message)
  if R.fun<1.e-11:
   w=np.zeros(n);v=0.;break
  w=R.ineqlin.marginals[n:]-R.ineqlin.marginals[:n]
  v,t=negative_min(w[start:]*z,z)
  if v>=-2e-10 or t in P:break
  P.append(t)
 a=scale*rf(R.x[0]);terms=[]
 for t,weight in zip(P,R.x[1:]):
  if weight<=0:continue
  mass=scale*rf(weight)
  if t==1:k='inf';coef=mass/T
  else:
   k=T*rf(t)/(1-rf(t))if t>0 else x[start]/10**14
   coef=mass*(T+k)/T
  terms.append((k,coef))
 out=upper(x,l,u,a,terms)
 support=[rf(q)for q in w]
 support[-1]+=max(F(0),-sum(support),rf(-v))+F(1,10**10)
 lo=-sum(max(a*y,a*z)for a,y,z in zip(support,l,u))/sum(map(abs,support))
 out.update(lo=str(max(F(0),lo)),weights=list(map(str,support))if lo>0 else [])
 return out

def subset(rows,skip,mean=False):
 x=[];l=[];u=[]
 for i,(q,j,vals)in enumerate(rows):
  if i in skip:continue
  v=[F(t)for t in vals if t!=None]
  x.append(F(q));l.append(sum(v)/len(v) if mean else min(v));u.append(sum(v)/len(v) if mean else max(v))
 return x,l,u

def solve_all(item):
 name,rows,mode=item
 tab={}
 for d in (0,1,2):
  for skip in combinations(range(len(rows)),d):
   x,l,u=subset(rows,skip,mode=='mean')
   if not max(u)>min(l):
    v=dict(base=str(min(l)),terms=[],hi='0',lo='0',weights=[])
    out=dict(mix=v)
    if mode=='raw':out['single']=dict(base=v['base'],terms=[],hi='0',lo='0')
   elif mode=='base':out={'mix':nonnegative(x,l,u)}
   else:
    m=cs.mixture(x,l,u)
    if mode=='raw':
     v=cs.single(x,l,u)
     if F(v['hi'])<F(m['hi']):m.update({k:v[k]for k in ('terms','base','hi')})
     v['lo']=str(max(F(v['lo']),F(m['lo'])))
     out={'mix':m,'single':v}
    else:out={'mix':m}
   tab[','.join(map(str,skip))]=out
 return name,tab
def datasets(key):
 if key=='repo':
  from refine import table
  return table(key)
 if key=='old':return {n:v for n,v in json.loads(Path('source/earlier.json').read_bytes()).items()if n not in ('G1','G2')}
 if key in ('main','extra'):
  a=json.loads(Path('source/cftr.json').read_bytes())
  return {n:v for n,v in a.items() if (n.startswith('A_') if key=='main'else n.startswith('F')or (n.startswith('S_')and n.endswith('_C')))}
 return json.loads(Path('source/'+key+'.json').read_bytes())
def run(key,mode):
 data=datasets(key);out={}
 from concurrent.futures import ProcessPoolExecutor
 with ProcessPoolExecutor(max_workers=3)as pool:
  for k,v in pool.map(solve_all,[(n,r,mode)for n,r in data.items()]):
   out[k]=v
   print(key,mode,k,len(v),flush=True)
 dump('proof/'+key+'_'+mode+'.json',out)
if __name__=='__main__':
 Path('proof').mkdir(exist_ok=True)
 for a in sys.argv[1:]:run(*a.split('/'))
