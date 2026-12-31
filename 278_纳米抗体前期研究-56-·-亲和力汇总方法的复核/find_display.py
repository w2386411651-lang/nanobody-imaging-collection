"""Optional exploration only. Generates candidates. Standard-library verify.py checks them exactly."""
from actual import *
import numpy as np
from scipy.optimize import minimize
def find():
    out=[]
    for row in inp("source/table"):
        p=row['panel'];n=int(row['n'])
        a=[t for t in inp('source/visible')if t['panel']==p]
        X,Y,Z=np.array([[float(k[t])for k in a]for t in 'XYZ'])
        v0=np.r_[X,Y,Z]
        steps=np.array([float(unit(F(z),3))for z in v0])
        v0=np.array([float(format(z,'.14g')) for z in v0])
        v0=np.floor(v0/steps+0.5000000001)*steps
        target,h=np.array([[float(k) for k in parse(row[f])] for f in 'XYZuvw']).T
        def f(z):
            x=X+z[:n]*steps[:n];t=Z+z[n:2*n]*steps[-n:]
            y=x*t;g=np.stack([x,y,t])
            m=np.exp(np.log(g).mean(axis=1))
            d=np.std(g,axis=1,ddof=1)
            return np.r_[(g.flatten()-v0)/steps,(np.r_[m,d]-target)/h]
        def bounds(v):
            y=f(v);return np.r_[v[-1]-y,v[-1]+y]
        sol=minimize(lambda z:z[-1],np.r_[np.zeros(2*n),5.],method='SLSQP',constraints=[dict(type='ineq',fun=bounds)],options={'maxiter':500,'ftol':1e-9})
        print(p,max(abs(f(sol.x))))
        x=X+sol.x[:n]*steps[:n];t=Z+sol.x[n:2*n]*steps[-n:]
        for k,w,v in zip(a,x,t):out.append((p,k['sheet_row'],format(w,'.13g'),format(v,'.13g')))
    put('display_case','panel sheet_row x z',out)
if __name__=='__main__':find()
