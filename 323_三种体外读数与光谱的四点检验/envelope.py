"""Rectangular reading envelopes for the actual PDF paths, including x offsets."""
from spectra import *
def boxes(lams,dx=.4935,axis='ticks'):
    xaxis=np.array(raw['x']);baseline=raw['y'][4]
    z=[]
    paths=[np.array([(a,b,c,d) for p in raw['cd'][k] for (a,b),(c,d) in zip(p,p[1:])]).T for k in 'NDR']
    for lam in lams:
        x=np.interp(lam,np.arange(200,251,10),xaxis) if axis=='ticks' else xaxis[0]+(lam-200)*(xaxis[-1]-xaxis[0])/50
        triple=[]
        for a,b,c,d in paths:
            ins=(np.minimum(a,c)<=x+dx)&(np.maximum(a,c)>=x-dx)
            aa,bb,cc,dd=[u[ins] for u in [a,b,c,d]]
            assert len(aa)>0
            tv=np.divide(1,cc-aa,out=np.zeros_like(aa),where=aa!=cc)
            lower=np.where(aa==cc,0,np.clip((x-dx-aa)*tv,0,1))
            upper=np.where(aa==cc,1,np.clip((x+dx-aa)*tv,0,1))
            y=np.r_[bb+(dd-bb)*lower,bb+(dd-bb)*upper]
            triple.append([baseline-y.max(),baseline-y.min()])
        z.append(triple)
    return np.array(z)
def outer(lams,B,mode):
    # For each cut allow the most favourable x in each of the three traces,
    # even allowing independent shifts and filling any holes in the y ranges.
    n=len(lams)
    sa=B[:,:,0].copy();sa[:,:2]=B[:,:2,1]
    sb=B[:,:,1].copy();sb[:,:2]=B[:,:2,0]
    A,b,start,gain=setup(lams,sa,mode)
    T,h,_,_=setup(lams,sb,mode)
    A[n:2*n]=T[n:2*n];b[n:2*n]=h[n:2*n]
    params,dual=solve(A,b,start)
    return dict(mode=mode,epsilon_pt=float(params[-1]),stroke_units=float(params[-1]/.987),
           active_nm=[float(lams[i%n]) for i,m in dual if i<2*n],solution=params.tolist(),dual=dual)
if __name__=='__main__':
    lams=np.arange(203,251)
    for dx in [0,.4935,.987,1.974]:
        B=boxes(lams,dx)
        for mode in ['fixed','offset','gain','gain_offset','gain_linear']:
            f=outer(lams,B,mode)
            print(dx,mode,round(f['stroke_units'],4),f['active_nm'])
        print('identity',np.max(B[:,0,0]-B[:,2,1])/2/.987)
