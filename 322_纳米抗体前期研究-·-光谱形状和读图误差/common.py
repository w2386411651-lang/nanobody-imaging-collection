"""Joint interval feasibility for one unknown shape with positive gains.
Two disjoint feasible sets provide a single simultaneous two-shape construction.
Only the already published graph columns are constrained."""
import numpy as np
from rank_test import solve
from itertools import combinations
def constraints(x,box,delta=0):
    m=box.shape[1]
    t=(x-np.mean(x))/np.ptp(x)
    eye=np.eye(3*m-2);g=np.vstack([np.zeros(3*m-2),eye[m:2*m-1]])
    h=np.vstack([np.zeros(3*m-2),eye[2*m-1:]])
    A=[]
    for j in range(len(x)):
        keep=np.where(np.isfinite(box[j,:,0]))[0]
        for i,k in combinations(keep,2):
            for a,b in ((i,k),(k,i)):
                u=(box[j,a,0]-delta)*eye[a]-(box[j,b,1]+delta)*eye[b]
                v=(g[a]-g[b])+t[j]*(h[a]-h[b])
                A.append(u+v)
    return np.array(A)
def global_fit(x,box,delta=0):
    m=box.shape[1]
    if m==1:return dict(n=1,y=[1.],gap=-1.)
    M=constraints(x,box,delta)
    # sum inverse gains = m, affine baseline of row zero is zero.
    # Minimize largest interval violation or largest negative inverse gain.
    M=np.vstack([M,-np.eye(3*m-2)[:m]])
    A=M[:,1:].copy()
    A[:,:m-1]-=M[:,0:1]
    A=np.column_stack([A,-np.ones(len(A))]);b=-m*M[:,0]
    init=np.r_[np.ones(m-1),np.zeros(2*m-2),1+np.max(abs(A[:,:m-1]).sum(1))+np.max(abs(b))]
    y,dual=solve(A,b,init)
    theta=np.r_[m-y[:m-1].sum(),y[:-1]]
    ans=dict(n=m,y=theta.tolist(),gap=float(y[-1]),dual=dual)
    return ans
def witness(x,B,fit,delta=0):
    m=B.shape[1];theta=np.array(fit['y'])
    t=(x-np.mean(x))/np.ptp(x)
    adj=np.r_[0,theta[m:2*m-1]]+np.outer(t,np.r_[0,theta[2*m-1:]])
    low=(B[:,:,0]-delta)*theta[:m]+adj
    high=(B[:,:,1]+delta)*theta[:m]+adj
    lo=np.where(np.isfinite(low),low,-np.inf).max(1)
    hi=np.where(np.isfinite(high),high,np.inf).min(1)
    assert (lo<=hi+1e-7).all() and np.min(theta[:m])>1e-8
    s=np.where(np.isfinite(lo),lo,0)*.5+np.where(np.isfinite(hi),hi,0)*.5
    pred=(s[:,None]-adj)/theta[:m]
    assert np.nanmax(pred-B[:,:,1])<=delta+1e-7 and np.nanmax(B[:,:,0]-pred)<=delta+1e-7
    return s.tolist()
def partition(x,B):
    # Lexical order, fewest groups first. The latent shapes are arbitrary functions.
    n=B.shape[1]
    for k in range(1<<(n-1)):
        ids=[j for j in range(n) if (k<<1)&(1<<j)]
        groups=[j for j in range(n) if j not in ids],ids
        candidate=[]
        for subset in groups:
            if not subset:continue
            b=B[:,subset,:]
            r=global_fit(x,b)
            if r['gap']>=-1e-8:break
            r['shape']=witness(x,b,r)
            r['ids']=subset
            candidate.append(r)
        else:return candidate
    return None
