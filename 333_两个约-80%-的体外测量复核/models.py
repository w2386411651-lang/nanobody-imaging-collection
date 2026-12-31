"""Dimensionless comparisons of chart scales. No binding model is fitted."""
import numpy as np
from functools import lru_cache
from itertools import combinations
# The printed labels divided by the highest label, as exact fractions.
LABEL=np.array([6000,3000,1500,750,375,187,97,46])/6000
IDEAL=.5**np.arange(8)

def rect(section,axes,pad=0):
    out=[]
    for k in range(2):
        y=section[k]
        off=pad/abs(axes[k]['y'][1])
        out.append(np.stack([np.array(y['lo'])-off,np.array(y['hi'])+off],axis=1))
    return out

def slope_set(x,y,offset):
    # Require all y_lower_i - b*x_upper_i <= y_upper_j - b*x_lower_j.
    if offset:
        coef=x[:,1,None]-x[:,0][None,:]
        rhs=y[:,0,None]-y[:,1][None,:]
    else:
        coef=np.r_[x[:,1],-x[:,0]]
        rhs=np.r_[y[:,0],-y[:,1]]
    if (rhs[coef==0]>0).any():return None
    lo=max(0.,float(np.max(rhs[coef>0]/coef[coef>0])))
    hi=float(np.min(rhs[coef<0]/coef[coef<0]))
    if hi<lo:return None
    return [lo,hi]

def vertical(u,v):
    return dict(gain=slope_set(u[:-1],v,False),affine=slope_set(u[:-1],v,True),
      individual=np.stack([v[:,0]/u[:-1,1],v[:,1]/u[:-1,0]],axis=1).tolist(),
      reject80=np.flatnonzero((.8*u[:-1,1]<v[:,0])|(.8*u[:-1,0]>v[:,1])).tolist(),
      neighbor_excluded=np.flatnonzero((u[1:,1]<v[:,0])|(u[1:,0]>v[:,1])).tolist())

def split(z):
    out=[]
    for l,h in sorted(z):
        if not out or l>out[-1][1]+1.e-9:out.append([float(l),float(h)])
        else:out[-1][1]=max(out[-1][1],float(h))
    return out

@lru_cache(None)
def triples(n):
    return np.array(list(combinations(range(n),3))).T

def slacks(x,lo,hi):
    i,j,k=triples(len(x))
    return ((x[k]-x[i])*hi[j]-(x[k]-x[j])*lo[i]-(x[j]-x[i])*lo[k])

def horizontal(u,v,labels=LABEL,shape=True,positive_domain=False):
    # Test common normalized abscissa multiplier 0..1. In each open ordering
    # interval the chord inequalities for a concave graph are affine in q.
    a=labels; b=labels[:-1]
    knots=np.unique(np.r_[0.,1.,(a[:,None]/b[None,:]).ravel()])
    knots=knots[knots<=1]
    bands=np.vstack([u,v])
    out=[]
    for l,h in zip(knots,knots[1:]):
        x=np.r_[a,.5*(l+h)*b]
        idx=np.argsort(x)
        lo,hi=bands[idx].T
        floor=np.maximum.accumulate(lo)
        if (floor>hi+1.e-9).any():continue
        if shape:
            if positive_domain:
                inside=int(np.flatnonzero(idx==len(a)-1)[0])
                lo=lo[inside:].copy()
                lo[0]=floor[inside]
                hi=hi[inside:]
                idx=idx[inside:]
            s=slacks(np.r_[a,l*b][idx],lo,hi)
            t=slacks(np.r_[a,h*b][idx],lo,hi)
            if (np.maximum(s,t)<-1.e-10).any():continue
            d=(t-s)/(h-l)
            L=max([l]+(l-s[d>1.e-9]/d[d>1.e-9]).tolist())
            H=min([h]+(l-s[d< -1.e-9]/d[d< -1.e-9]).tolist())
            if L<=H+1.e-10 and H>l+1.e-10 and L<h-1.e-10:out.append([L,H])
        else:out.append([l,h])
    # At ties a single fitted value must lie in both intervals.
    for q in knots[1:]:
        x=np.r_[a,q*b]
        keys,inv=np.unique(np.round(x,13),return_inverse=True)
        lo=np.array([bands[inv==j,0].max() for j in range(len(keys))])
        hi=np.array([bands[inv==j,1].min() for j in range(len(keys))])
        low=np.maximum.accumulate(lo)
        if (low>hi+1.e-9).any():continue
        if positive_domain:
            start=np.searchsorted(keys,a[-1]-1.e-10)
            keys,lo,hi=keys[start:],lo[start:],hi[start:]
            lo[0]=low[start]
        if not shape or min(slacks(keys,lo,hi))>=-1.e-9:out.append([q,q])
    return split(out)

def summary(u,v):
    return dict(vertical=vertical(u,v),monotone=horizontal(u,v,shape=False),
                concave=horizontal(u,v),inside=horizontal(u,v,positive_domain=True),
                ideal=horizontal(u,v,IDEAL))

def needed(section,ax):
    checks={'gain':lambda u,v:slope_set(u[:-1],v,False)!=None,
            'affine':lambda u,v:slope_set(u[:-1],v,True)!=None,
            'fixed80':lambda u,v:not vertical(u,v)['reject80'],
            'neighbor':lambda u,v:not vertical(u,v)['neighbor_excluded']}
    out={}
    for name,func in checks.items():
        a,h=0.,12.
        assert func(*rect(section,ax,h))
        for _ in range(40):
            mid=(a+h)/2
            if func(*rect(section,ax,mid)):h=mid
            else:a=mid
        out[name]=h
    return out
