"""Compatibility of interval-valued measurements. No biological model is fit."""
from math import inf
import numpy as np
from measure import norm

def affine(boxes):
    # y = m x + b. At m>=0 the intercept must lie in every
    # [ylo - m*xhi, yhi - m*xlo]. Pair all lower and upper bounds.
    lo,hi=0.,inf
    for (_,xhi),(yl,_) in boxes:
        for (xlo,_),(_,yu) in boxes:
            q=xhi-xlo
            if q>0:lo=max(lo,(yl-yu)/q)
            elif q<0:hi=min(hi,(yl-yu)/q)
            elif yl>yu:return None
    return [lo,hi] if hi>=lo else None

def common(boxes):
    lo=max(l/b for (a,b),(l,u) in boxes)
    hi=min((u/a for (a,b),(l,u) in boxes if a>0),default=inf)
    return [lo,hi]

def compatible(boxes,which):
    if which=='same':
        return all(a<=u and b>=l for (a,b),(l,u) in boxes)
    if which=='gain':
        low,high=common(boxes)
        return low<=high
    if which=='affine':
        return affine(boxes)!=None
    if which=='anchored':
        return affine(boxes+[((1.,1.),(1.,1.))])!=None
    if which=='square':
        return all(a<=u*u and b>=l*l for (a,b),(l,u) in boxes)
    raise ValueError(which)

def threshold(boxes,which):
    # Smallest common absolute half-range added to DSC only.
    def ok(d):
        return compatible([((max(0,a-d),min(1,b+d)),y) for (a,b),y in boxes],which)
    if ok(0):return 0.
    l,u=0.,1.
    assert ok(u)
    for _ in range(62):
        m=(u+l)/2
        if ok(m):u=m
        else:l=m
    return u

def bar(im,x,y):
    mask=im[y-10:y+8,x-18:x+19]<98
    long=np.flatnonzero(mask.sum(axis=1)>32)+y-10
    cap=np.flatnonzero(mask.sum(axis=1)==16)+y-10
    assert 2<=len(long)<=3
    center=long.mean().item()
    err=center-min(cap).item() if cap.size else 0.
    return center,err

def thermal10(im):
    specs=[((901,216),(973,336)),((1080,333),(1152,461)),((1258,489),(1331,545))]
    pts=[]
    for a,b in specs:
        y,sd=bar(im,*a)
        x,no=bar(im,*b)
        assert no==0 and 0<sd<6
        pts.append((x,y,sd))
    assert np.mean(im[19:22,848:1381])<115 and np.mean(im[556:559,848:1381])<135
    origin,one=557.,20.
    def boxes(pad):
        return [(norm(x,origin,one,pad),norm(y,origin,one,pad,sd)) for x,y,sd in pts]
    results={'center':[], 'readings_px':pts,'cases':{}}
    for x,y,sd in pts:
        binding=norm(y,origin,one)[0]
        peak=norm(x,origin,one)[0]
        results['center'].append({'binding':binding,'thermal':peak,
                'binding_over_peak':binding/peak,'difference':binding-peak,
                'square_error':binding**2-peak})
    cases=['same','gain','affine','anchored','square']
    for p in (0,2,4,8):
        bands=boxes(p)
        result={'bounds':bands,
                'min_differences':[v-b for (a,b),(v,w) in bands],
                'possible':{k:compatible(bands,k) for k in cases},
                'extra_sensor_halfwidth':{k:threshold(bands,k) for k in cases},
                'gain_required':common(bands)}
        results['cases'][str(p)]=result
    return results
