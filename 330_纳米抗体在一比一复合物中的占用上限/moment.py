"""Conditional whole-trace tests with exact moments of a piecewise-linear interpolant."""
from itertools import product
import numpy as np
from lines import curves

def weights(s):
    # For fixed s-grid, mass and first moment are linear in the nodal heights.
    # Clip to [1,4] with interpolation of endpoints.
    d=np.diff(s)
    a=np.clip((1-s[:-1])/d,0,1)
    b=np.clip((4-s[:-1])/d,0,1)
    c0=(b-a)*d;c1=(b*b-a*a)*d/2;c2=(b**3-a**3)*d/3
    def agg(l,r):return np.r_[l,0.]+np.r_[0.,r]
    m=agg(c0-c1,c1)
    w=agg(s[:-1]*(c0-c1)+d*(c1-c2),s[:-1]*c1+d*c2)
    return m,w

def mean(s,h):
    m,w=weights(s)
    return float(w@h/(m@h))

def extreme(s,low,high,select_high):
    # Dinkelbach iteration: exact best vertex once the sign pattern stabilizes.
    m,w=weights(s)
    r=2.5
    for i in range(40):
        v=np.where(((w-r*m)>0)==select_high,high,low)
        y=(w@v)/(m@v)
        if abs(y-r)<1e-12:return float(y)
        r=y
    raise AssertionError('no convergence')

def limits(a,code,ax):
    wide=[[],[],[]]
    for d,how in product((42,70,95),('mid','long')):
        s,t=curves(a,code,ax,d,how)
        y,span,gaps=t[0]
        assert not gaps
        h=ax['y'][1]-y
        for j,pad in enumerate([0,2,4]):
            for direction in (False,True):
                # First scenario varies center only, two others include full half-stroke envelope.
                width=span+pad if pad else 0.
                wide[j].append(extreme(s,np.maximum(0,h-width),np.maximum(0,h+width),direction))
    return [[min(q),max(q)] for q in wide]

def transport(a,code,ax,m):
    s,t=curves(a,code,ax)
    z=ax['y'][1]
    n,g=[mean(s,np.maximum(0,z-y)) for y,span,gaps in t]
    lim=limits(a,code,ax)
    p=m['cap'];p_hi=m['interval'][1]
    def ceiling(x,k):return (1-x)*(1.72+k*.042)+x*(3.35+k*.026)
    def implied(y,free,cx):return (y-free)/(cx-free)
    return dict(n=n,g=g,lim=lim,cap=ceiling(p,0),
                implied_n=implied(n,1.72,3.35),implied_g=implied(g,2.84,3.35),
                need=[m['N']*implied(n,1.72,3.35),m['G']*implied(g,2.84,3.35)],
                ceilings=[ceiling(p_hi,k) for k in (0,1,2)],
                uv_ceiling=ceiling(m['uv_relaxed'][1],1),
                uv_grid=[ceiling(m['uv_relaxed'][1],k) for k in (0,1,2)],
                uv_sum_grid=[ceiling(m['uv_sum'][1],k) for k in (0,1,2)],
                min_extra_zero=max(0,n/ceiling(p,0)-1),
                shift_req=(n-ceiling(p,0))/(1.63),
                min_complex=1.72+(n-1.72)/p)

def common_shift(a,plots,ms,vals):
    # Constructive counterexample only: shared small pixel baseline change
    # and a common multiplier for G/N. No instructions to adjust a real instrument.
    stacks=[]
    for i,(panel,m,v) in enumerate(zip(plots,ms,vals)):
        ax=panel['axis']
        s,t=curves(a,'BC'[i],ax)
        stacks.append((s,ax['y'][1]-t[0][0],m['cap'],v['implied_g']))
    def evaluate(d):
        out=[]
        for s,h,p,vg in stacks:
            v=(mean(s,np.maximum(0,h+d))-1.72)/1.63
            out.append(dict(n=v,g=vg,ratio=p,multiplier=v/vg/p))
        return out
    def delta(d):
        left,right=evaluate(d)
        return left['multiplier']-right['multiplier']
    l,h=0.,2.
    assert delta(l)>0>delta(h)
    for _ in range(60):
        d=(l+h)/2
        if delta(d)>0:l=d
        else:h=d
    fit=evaluate(h)
    k=fit[0]['multiplier']
    for u in fit:
        assert 0<u['n']<1 and 0<u['g']<1 and abs(u['n']-u['g']*u['ratio']*k)<1e-10
    return dict(centers=evaluate(0),shift=h,example=fit,scale=k)
