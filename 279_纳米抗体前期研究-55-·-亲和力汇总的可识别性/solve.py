"""Optional search for normalized feasibility witnesses. Not used in verification."""
import numpy as np
from scipy.optimize import minimize
from core import *
def sample(row,sd,seed,trials=5):
 rng=np.random.default_rng(seed);n=int(row['n'])
 m,d=np.array([list(map(float,parse(row[f])))for f in 'XYZuvw']).T
 scale=np.array([m[0],m[0]*m[2],m[2]]*2)
 goal=m/scale;g=d/scale;fac=(n-1)*(1 if sd else n)
 def f(q):
    x,z=q[:n],q[n:];b=np.stack([x,x*z,z]);mu=b.mean(axis=1)
    return (np.r_[mu,np.sqrt(np.sum((b-mu[:,None])**2,axis=1)/fac)]-goal)/g
 best=1e8;ans=None
 for j in range(trials):
    def vec(u):
        x=rng.normal(size=n);x-=x.mean()
        return np.maximum(.001,1+x*u*np.sqrt(fac)/np.linalg.norm(x))
    q=np.concatenate([vec(goal[i])for i in (3,5)])
    def ff(z):
        y=f(z[:-1]);return np.r_[z[-1]+y,z[-1]-y]
    a=minimize(lambda t:t[-1],np.r_[q,max(abs(f(q)))],bounds=[(1e-8,n+1)]*(2*n)+[(0,None)],constraints=[dict(type='ineq',fun=ff)],method='SLSQP',options={'ftol':1e-10,'maxiter':300})
    q=a.x[:-1];r=max(abs(f(q)))
    if r<best:best=r;ans=q.copy()
    if best<.499:break
 return best,ans
def main():
 out=[]
 for tab,sd,ids in [('reported',0,[18,31,14,15]),('reported',1,[7,8,9,14,31]),('external',0,[4])]:
    for i in ids:
        row=next(d for d in inp('source/'+tab) if int(d['row'])==i)
        n=int(row['n']);v,x=sample(row,sd,345+100*sd+i,10 if n>2 else 3)
        print(tab,sd,i,round(float(v),9),x.round(4),flush=True)
        if v<1:out.append([tab,i,n,sd,' '.join(format(q,'.15g')for q in x)])
 put('extra','table row n sd normalized',out)
if __name__=='__main__':main()
