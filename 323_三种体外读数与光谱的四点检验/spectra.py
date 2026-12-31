"""Geometry of a published vector chart. All fits use graph units, no biological model fitting."""
from pathlib import Path
import json,numpy as np
root=Path(__file__).resolve().parent
raw=json.loads((root/'chart_paths.json').read_bytes())
def cuts(paths,x):
    out=[]
    for p in paths:
        for (a,b),(c,d) in zip(p,p[1:]):
            if min(a,c)<=x<=max(a,c):
                if a==c:out.extend((b,d))
                else:out.append(b+(d-b)*(x-a)/(c-a))
    assert out
    return min(out),max(out)

def cd(grid,axis='ticks'):
    ticks=raw['x']
    z=raw['y'][4]
    scale=(raw['y'][-1]-raw['y'][0])/30
    def one(lam):
        x=np.interp(lam,np.arange(200,251,10),ticks) if axis=='ticks' else ticks[0]+(lam-200)*(ticks[-1]-ticks[0])/50
        return [(z-np.mean(cuts(raw['cd'][k],x))) for k in ('N','D','R')]
    return np.array([one(v) for v in grid]),scale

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

def setup(lams,signals,mode):
    # w=1/(1+gain), p=native coefficient*w, q=denatured coefficient*w
    # minimize absolute standardized residual w*R-p*N-q*D-offset-slope*z.
    N,D,R=signals.T
    gain=mode in ('gain','gain_offset','gain_linear')
    if gain:
        z=R;cols=[-R-N,-R-D];start=[.46,.04]
    else:
        z=(R-D)/2;cols=[D-N];start=[.46]
    if 'offset' in mode or 'linear' in mode:
        cols.append(np.ones(len(z)));start.append(0.)
    if 'linear' in mode:
        cols.append((np.array(lams)-225)/25);start.append(0.)
    g=np.column_stack(cols);nr=g.shape[1]
    A=np.column_stack([np.vstack((g,-g)),-np.ones(2*len(z))])
    b=np.r_[-z,z]
    c=np.eye(nr+1)[:2 if gain else 1]
    A=np.vstack([A,-c,c.sum(axis=0)])
    b=np.r_[b,np.zeros(len(c)),1. if gain else .5]
    return A,b,[*start,1000.],gain

def fit(lams,signals,mode):
    A,b,start,gain=setup(lams,signals,mode)
    params,dual=solve(A,b,start)
    if gain:p,q=params[:2];w=1-p-q;rest=params[2:-1]
    else:p=params[0];q=.5-p;w=.5;rest=params[1:-1]
    assert w>1e-5 and p+q>1e-5
    return dict(mode=mode,per_trace_pt=float(params[-1]),stroke_units=float(params[-1]/.987),
                native_weight=float(p/(p+q)),gain=float((p+q)/w),offset_and_slope_pt=(-rest/w).tolist(),
                active_nm=[float(lams[i%len(lams)]) for i,m in dual if i<2*len(lams)],solution=params.tolist(),dual=dual)
def allowance(signals,delta):
    a,b=0.,1.
    lower=upper=None
    for i,(n,d,r) in enumerate(signals):
        if abs(n-d)<1e-9:
            if abs(r-d)>2*delta:return None
            continue
        l,h=sorted([(r-d+2*s*delta)/(n-d) for s in [-1,1]])
        if l>a:a=l;lower=i
        if h<b:b=h;upper=i
    return [a,b] if a<=b+1e-8 else None
if __name__=='__main__':
    for lam in [np.arange(203,251),np.arange(203,250.1,.25)]:
        s,scale=cd(lam)
        print(len(lam),scale)
        for m in ['fixed','offset','gain','gain_offset','gain_linear']:
            a=fit(lam,s,m)
            print(m,*[round(a[k],4) for k in ('per_trace_pt','stroke_units','native_weight','gain')],a['active_nm'])
        for fac in [.5,1,1.5,2]:
            print(fac,allowance(s,.987*fac))
