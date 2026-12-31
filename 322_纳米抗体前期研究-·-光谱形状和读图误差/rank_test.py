"""Chebyshev distance of interval-valued curves to affine dependence after detrending."""
import numpy as np
from itertools import product
def solve(A,b,initial):
    """Minimize last variable under A x <= b. Maintain independent active rows.
    A feasible primal answer and nonnegative dual weights certify each minimax value."""
    y=np.array(initial,float)
    c=np.eye(len(y))[-1]
    active=[]
    assert np.max(A@y-b)<1e-7
    for iteration in range(2000):
        K=A[active,:]
        mu=np.linalg.lstsq(K.T,-c,rcond=None)[0]
        direction=-c-K.T@mu
        if np.linalg.norm(direction)<1e-8:
            if len(mu) and min(mu)<-1e-8:
                del active[int(np.argmin(mu))]
                continue
            break
        slack=b-A@y
        v=A@direction
        idx=np.flatnonzero(v>1e-8)
        assert len(idx)
        k=idx[np.argmin(slack[idx]/v[idx])]
        active.append(int(k))
        y+=direction*slack[k]/v[k]
        if len(active):y+=np.linalg.lstsq(A[active],b[active]-A[active]@y,rcond=None)[0]
    else:raise ValueError('did not converge')
    assert (A@y-b).max()<2e-7 and mu.min()>-2e-8
    assert abs(y[-1]+b[active]@mu)<2e-7 and np.max(abs(K.T@mu+c))<2e-7
    return y,[[int(i),float(m)] for i,m in zip(active,mu)]


def problem(x,box,sign):
    # Minimize the residual of sum(s_i a_i y_i) - L(x), a_i >=0, sum a_i=1.
    # Eliminate a_0. The absolute sum of the weights is exactly one.
    m=len(x); k=len(sign)
    assert box.shape==(m,k,2) and np.all(box[:,:,1]>=box[:,:,0]) and min(np.diff(x))>0
    s=np.array(sign)
    t=(x-np.mean(x))/np.ptp(x)
    U=box*s[None,:,None]
    low=U.min(axis=2); high=U.max(axis=2)
    g=np.vstack((low,-high))
    mat=np.column_stack([g[:,1:]-g[:,0:1],np.r_[np.ones(m),-np.ones(m)],np.r_[t,-t],-np.ones(2*m)])
    pos=np.eye(k+2)[:k-1]
    A=np.vstack((mat,-pos,pos.sum(axis=0)))
    b=np.r_[-g[:,0],np.zeros(k-1),1.]
    start=np.r_[np.full(k-1,1/k),0,0,np.max(abs(g))+1.]
    return A,b,start

def piece(x,box,sign):
    A,b,start=problem(x,box,sign)
    y,dual=solve(A,b,start)
    weights=np.array([1-sum(y[:-3]),*y[:-3]])*np.array(sign)
    return dict(sign=list(sign),eps=float(y[-1]),weights=weights.tolist(),tilt=y[-3:-1].tolist(),dual=dual)
def ranktest(x,box,signs=None):
    x=np.asarray(x,dtype=float);box=np.asarray(box,dtype=float)
    k=box.shape[1]
    if signs is None:signs=[(1,*v) for v in product([1,-1],repeat=k-1)]
    parts=[piece(x,box,s) for s in signs]
    j=int(np.argmin([p['eps'] for p in parts]))
    return dict(eps=max(0.,parts[j]['eps']),raw_min=parts[j]['eps'],best=j,parts=parts)
def center(x,B,signs=None):
    return ranktest(x,np.repeat(B.mean(axis=2,keepdims=True),2,axis=2),signs)
def curves(x,B,t):
    # Explicit witness of near dependence. Clamp to boxes, then use the extra margin.
    p=t['parts'][t['best']]; w=np.array(p['weights'])
    line=np.array(p['tilt']);z=line[0]+(x-np.mean(x))/np.ptp(x)*line[1]
    U=B*w[None,:,None];lo=U.min(2).sum(1);hi=U.max(2).sum(1)
    use=np.clip(-z,lo,hi); alpha=(use-lo)/np.maximum(hi-lo,1.e-13)
    vals=np.where(w>=0,B[:,:,0],B[:,:,1])+(alpha[:,None]*np.sign(w))*np.ptp(B,axis=2)
    vals-=np.outer(use+z,np.sign(w))
    assert max(np.max(vals-B[:,:,1]),np.max(B[:,:,0]-vals))<=t['eps']+1.e-6
    assert np.max(abs(vals@w+z))<1e-7
    return vals
