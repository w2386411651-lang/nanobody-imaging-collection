"""Area shares and SDs in percentage points. All witness fractions are exact."""
from fractions import Fraction as F
from itertools import product
from math import sqrt

def admissible(b,u):
    assert b>0 and u>0 and b+u<=100
    return b,100-u

def witness_means(b,u,p):
    """Two rows [weight, bound, free]. p denotes two-peak bound percent."""
    assert b<=p<=100-u
    return [[p/100,100*b/p,F(0)],[1-p/100,F(0),100*u/(100-p)]]

def upper(b,u,sb,su):
    return 100-100*u*u/(u*(b+u)+su*(sb+su))

def extremizer(b,u,sb,su):
    """Attains upper when both support points are on the simplex."""
    p=su**2/(u**2+su**2)
    v=[[p,b-u*sb/su,F(0)],[1-p,b+sb*su/u,u+su**2/u]]
    assert all(w>0 and x>=0 and y>=0 and 0<x+y<=100 for w,x,y in v)
    return v

def extremal_bound(b,u,sb,su,sq):
    qmin=(100*u-(sb+su)*sq)/(b+u)
    qmax=(100*u+(sb+su)*sq)/(b+u)
    return (100-qmax,100-qmin)

def moments(z,w):
    mean=w*z[0]+(1-w)*z[1]
    return [mean,sqrt(w*(1-w)) * float(abs(z[1]-z[0]))]

def alternate():
    # Existence witness only. Values deliberately constructed, not chromatography records.
    b=list(map(F,['79.54','89.53']))
    u=list(map(F,['1.727','4.284']))
    v=[100*y/(x+y) for x,y in zip(b,u)]
    w0,w1=F('.2204'),F('.8667')
    summaries=[moments(b,w0),moments(u,w0),moments([100-z for z in v],w1),moments(v,w1)]
    return dict(b=b,u=u,unbound=v,first_weights=[w0,w1],summaries=summaries)

def audit(data):
    D={k:tuple(map(F,v)) for k,v in data['peak'].items()}
    b,sb=D['total_bound']
    u,su=D['total_free']
    p,sp=D['two_bound']
    q,sq=D['two_free']
    assert p+q==100 and sp==sq
    e=F('0.005')
    t=b+u
    lo,hi=admissible(b,u)
    cases=list(product(*[(x-e,x+e) for x in (b,u,sb,su,sq)]))
    tight=upper(b+e,u-e,sb+e,su+e)
    by_sd=[extremal_bound(*x) for x in cases]
    controls={k:[F(a)+F(c) for a,c in v] for k,v in data['controls'].items()}
    ctrlavg=[sum(map(F,g))/5 for g in zip(*data['controls']['Tab1'])]
    assert min(F(r[0]) for r in data['controls']['Tab1'])>0
    return dict(mean_range=[lo,hi],mean_rounded=[lo-e,hi+e],gap=u-q,
        gap_after_rounding=u-q-2*e,other=100-t,by_ratio=100*b/t,
        ratio_range=[100*(b-e)/t,100*(b+e)/t],
        max_bound_sd=upper(b,u,sb,su),sd_example=extremizer(b,u,sb,su),
        rounded_max_bound_sd=tight,rounded_sd_example=extremizer(b+e,u-e,sb+e,su+e),
        covariance_need=100*u-t*q,covariance_cap=(sb+su)*sq,
        relaxed_sd_bound=extremal_bound(b,u,sb,su,sq),
        relaxed_sd_round=[min(y[0] for y in by_sd),max(y[1] for y in by_sd)],
        weight_cv_min=(u-q)/su,weight_cv_round=(u-q-2*e)/(su+e),
        swap=alternate(),fixed_b_required_u=b*q/p,
        totals=controls,ctrlavg=ctrlavg,avg_display=list(map(F,data['Tab1_average'])))
