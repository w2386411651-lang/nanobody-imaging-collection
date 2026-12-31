"""Independent six-parameter ratio-curve checks. Only requires source/traces.npz, NumPy, SciPy.
Midpoints stay in Celsius in all output columns. Prefixes denote the reciprocal scale:
c uses unshifted x, k uses x+273.15 with matched local slope, and alt uses x+273.15
with the unmodified reciprocal coefficient as an intentionally weak initialization.
No imported project routines and no variable projection.
"""
import csv, hashlib, os, sys
from pathlib import Path
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[name]='1'
sys.path.insert(0,'../../.research-deps')
import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit
from scipy.signal import savgol_filter

def fit(x, y, q, offset, keep_h=False):
    t,h,a,b,c,d=q[1:7]
    if h < 0:
        a,b,c,d=b,a,d,c
    # Re-express the two baselines about the nominal midpoint. Their four
    # coefficients remain free parameters throughout the joint optimization.
    step=np.ptp(x)
    z=(x-t)/step
    scale=np.std(y)
    center=y.mean()
    y0=(y-center)/scale
    beta=abs(h)/(t+(offset if keep_h else 0.0))**2
    start=np.array([t,np.log(beta),(a+c*t-center)/scale,(b+d*t-center)/scale,c*step/scale,d*step/scale])
    lower=[x[0],np.log(.002),-np.inf,-np.inf,-np.inf,-np.inf]
    upper=[x[-1],np.log(50.),np.inf,np.inf,np.inf,np.inf]
    start=np.clip(start,lower,upper)
    def calculate(p,jac):
        u,logk,ai,bi,aslope,bslope=p
        k=np.exp(logk)
        arg=k*(x-u)*(u+offset)/(x+offset)
        weight=expit(arg)
        left=ai+aslope*z
        right=bi+bslope*z
        if not jac:
            return (1-weight)*left+weight*right-y0
        dw=weight*(1-weight)*(right-left)
        return np.column_stack((dw*k*(x-2*u-offset)/(x+offset),dw*arg,1-weight,weight,(1-weight)*z,weight*z))
    ans=least_squares(lambda p: calculate(p,False),start,jac=lambda p: calculate(p,True),
                      bounds=(lower,upper),x_scale='jac',method='trf',
                      ftol=1e-13,xtol=1e-13,gtol=1e-13,max_nfev=1500)
    u,logk=ans.x[:2]
    k=np.exp(logk)
    bound=int(bool(any(ans.active_mask) or k<.00201 or k>49.99 or min(u-x[0],x[-1]-u)<1e-4))
    return dict(Tm=u, slope=k, SSE=2*ans.cost*scale**2, ok=int(ans.success), boundary=bound, rank=int(np.linalg.matrix_rank(ans.jac)))

def run():
    path=Path('source/traces.npz')
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='497d2a3f6f0dad64ddce8ab6e5bd9bb63d708de9b4d6d126a6d8f465e713311f'
    out=[]
    with np.load(path,allow_pickle=False) as data:
        for i in range(1,95):
            q=data['q'+str(i)]
            ratio=data['y'+str(i)]
            axis=np.linspace(22.,95.,len(ratio))
            assert np.allclose(axis[1:-1],data['x'+str(i)],rtol=0.,atol=1e-11)
            n=len(axis)-(200 if i in (24,71) else 0)
            x=axis[:n]
            y=savgol_filter(ratio[:n],window_length=21,polyorder=2,mode='interp')
            t,h,a,b,c,d=q[1:7]
            p=expit(h*(1/t-1/x))
            res=(a+c*x)*(1-p)+(b+d*x)*p-y
            rel=abs((res@res)/q[7]-1.)
            assert rel<1e-8
            row=dict(archive_index=i,cluster=int(q[0]),n=n,Tm_original=t,SSE_original=q[7],relative_SSE_check=rel)
            for name,g,alt in [('c',0,False),('k',273.15,False),('alt',273.15,True)]:
                v=fit(x,y,q,g,alt)
                row.update({name+'_'+key:val for key,val in v.items()})
            row.update(delta=row['k_Tm']-row['c_Tm'],alt_minus_k=row['alt_Tm']-row['k_Tm'])
            out.append(row)
    with open('direct.csv','w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,list(out[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(out)
    for mode in ['c','k','alt']:
        print(mode, 'failure/boundary/rank loss',sum(not r[mode+'_ok'] for r in out),
              sum(r[mode+'_boundary'] for r in out),sum(r[mode+'_rank']<6 for r in out))
    for field in ['delta','alt_minus_k']:
        v=np.array([r[field] for r in out])
        print(field, 'signed range', min(v),max(v),'absolute quartiles', np.percentile(abs(v),[25,50,75,100]),
              'counts',[(z,int((abs(v)>z).sum())) for z in (.1,.25,.5,1)])

if __name__=='__main__':
    run()

