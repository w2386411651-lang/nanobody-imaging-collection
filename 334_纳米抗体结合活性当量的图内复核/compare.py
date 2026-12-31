"""Figure-to-figure diagnostics only. No inference of experimental settings."""
import numpy as np
from optical import Trace,dots,runs

levels=np.array([10,30,50,70,90,100])
def poly(x):return -.016012*x+.002551*x*x+1.949e-6*x**3
def rounding(x):return .5e-6*(abs(x)+x*x)+.5e-9*abs(x)**3
def stats(diff):
    return dict(maxabs=float(max(abs(diff))),rmse=float(np.mean(diff**2)**.5),
                difference=diff.tolist())

def cubic(x,w):
    def design(a):return (a[:,None]/100)**np.arange(1,4)
    a=design(x)
    def predict(k,u):
        return design(u)@np.linalg.lstsq(a[k],levels[k],rcond=None)[0]
    keep=np.arange(6)
    loo=np.array([predict(keep!=j,x[j:j+1])[0] for j in keep])
    return dict(in_sample=stats(predict(keep,x)-levels),left_out=stats(loo-levels),
                eval=predict(keep,w).tolist())

def screen(b,d,axis,t,k):
    lo,hi=[v[::-1] for v in b.band(t,k)]
    eps=(1+k)/axis['D']['x'][1]
    slack=np.maximum(lo-d-eps,d-eps-hi)
    window=[float(max((d-eps)/hi)),float(min((d+eps)/lo))]
    return dict(raw_miss=int(sum(slack>0)),raw_gap=float(max(slack)),gain_bounds=window)

def fit(x,y):return float(x@y/(x@x))
def detail(b,c,d,e,t):
    x=b.val(t)[::-1];w=c.val(t)
    gain=fit(x,d);shift=float(np.mean(d-x))
    refit=cubic(x,w[1:])
    result=dict(B=x.tolist(),C=w.tolist(),pairs=[b.pair(t),c.pair(t)],gain=gain,offset=shift,
                cubic=refit,linear_delta_in_domain=stats(np.interp(w[1:7],x,levels)-e[:6]),models={})
    for key,a,h in [('direct',1,0),('gain',gain,0),('offset',1,shift),('ratio',1,0),('refit',1,0)]:
        u=a*w+h
        val=poly(u[1:])
        low,high=d[0],d[-1]
        if key=='ratio':val=100*val/poly(u[0])
        if key=='refit':
            val=np.array(refit['eval'])
            low,high=x[0],x[-1]
        inside=(u[1:]>=low)&(u[1:]<=high)
        result['models'][key]=dict(B_vs_D=stats(a*x+h-d) if key!='refit' else None,
            predicted=val.tolist(),E=stats(val-e),in_support=inside.tolist(),
            E_in_support=stats((val-e)[inside]))
    return result

def analyze(g,ax):
    d,e=dots(g,ax)
    b,c=[Trace(g,ax,k) for k in ('B','C')]
    times=np.arange(200,361)
    err=np.array([b.val(t)[::-1]-d for t in times])
    def best(mat):return int(times[np.argmin(np.mean(mat**2,axis=1))])
    t0=best(err)
    loocv=[]
    for j in range(6):
        t=best(np.delete(err,j,axis=1))
        z=b.val(350)[::-1]
        r=np.arange(6)!=j
        gg=fit(z[r],d[r])
        loocv.append(dict(omit=int(levels[j]),time=t,delta=float(b.val(t)[::-1][j]-d[j]),
                           gain=gg,gain_delta=float(z[j]*gg-d[j])))
    scan=[]
    for t in range(225,351):
        x=b.val(t)[::-1];a=fit(x,d)
        scan.append(dict(t=t,B=x.tolist(),gain=a,raw_max=float(max(abs(x-d))),
                         gain_max=float(max(abs(a*x-d))),
                         cases={str(k):screen(b,d,ax,t,k) for k in (0,2,4,8)}))
    spans={}
    for k in ('0','2','4','8'):
        q=[v['cases'][k] for v in scan]
        spans[k]=dict(raw=runs([r['raw_miss']==0 for r in q],225),
                      gain=runs([l<=h for l,h in [r['gain_bounds'] for r in q]],225),
                      at350=q[-1])
    cuts={}
    for cut in (95,140,185):
        x,y=dots(g,ax,cut)
        B,C=[Trace(g,ax,k,cut) for k in ('B','C')]
        cuts[str(cut)]=dict(best=best(np.array([B.val(t)[::-1]-x for t in times])),
                            at300=detail(B,C,x,y,300),at350=detail(B,C,x,y,350))
    return dict(D=d.tolist(),E=e.tolist(),labels=levels.tolist(),
            print_check=stats(poly(d)-levels),rounding_bound_210=float(rounding(210)),
            refit_D=cubic(d,c.val(300)[1:]),best=t0,leave_one_out=loocv,
            at={str(t):detail(b,c,d,e,t) for t in sorted({300,350,t0})},
            spans=spans,scan=scan,cuts=cuts,
            pixel_miss_350=[screen(b,d,ax,350,k)['raw_miss'] for k in range(9)])
