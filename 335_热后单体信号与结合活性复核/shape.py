"""Supplementary 10A check. Relative positive area only within the shared apex region."""
from measure import spans
import numpy as np

def dashed(im,j,cut):
    # Predicted guide bands from separately visible portions on both sides.
    l,r=[(257,270),(329,343),(404,414),(494,493)][j]
    pts=[]
    for x in [*range(112,300),*range(482,516)]:
        y=l+(x-110)*(r-l)/380
        seg=spans(im[round(y)-5:round(y)+6,x]<cut,round(y)-5)
        for a,b in seg:
            if abs((a+b)/2-y)<=2.5 and b-a<5:pts.append((x,(a+b)/2))
    assert len(pts)>=70 and sum(x>480 for x,y in pts)>5
    slope,intercept=np.polyfit(*zip(*pts),1)
    return np.array([slope*x+intercept for x in range(380,481)])

def curves(im,cut):
    bases=np.array([dashed(im,i,cut) for i in range(4)])
    lines=[]
    for x in range(380,481):
        sections=spans(im[:501,x]<cut)
        q1=sections[0]
        q3=next(s for s in sections if 355<=s[0]<410)
        q4=next(s for s in sections if 478<=s[0]<497)
        # Curve 2 crosses a dashed baseline of curve 1. Choose the closest
        # stroke to a piecewise guide, including their merged ink at crossings.
        y=np.interp(x,[380,397,409,427,437,450,460,480],[303,278,257,238,243,266,285,318])
        q2=min(sections,key=lambda s:abs((s[0]+s[1])/2-y))
        assert abs(.5*sum(q2)-y)<9
        lines.append([q1,q2,q3,q4])
    a=np.array(lines,dtype=float).transpose(1,0,2)
    assert abs(np.diff(a.mean(axis=2),axis=1)).max()<10
    return bases,a

def check(im):
    ds=[curves(im,t) for t in (100,150,200)]
    out={}
    for p in (None,2,4,8):
        area,peak=[],[]
        for base,ink in ds:
            m=ink.mean(axis=2)
            if p is None:
                low=high=np.maximum(0,base-m)
            else:
                low=np.maximum(0,base-ink[:,:,1]-2*p)
                high=np.maximum(0,base-ink[:,:,0]+2*p)
            def ext(lo,hi):
                return np.array([lo[1:]/hi[0],hi[1:]/lo[0]])
            peak.append(ext(low.max(axis=1),high.max(axis=1)))
            for half in (30,40,50):
                window=slice(50-half,51+half)
                area.append(ext(np.trapezoid(low[:,window],axis=1),np.trapezoid(high[:,window],axis=1)))
        def ranges(ivs):
            a=np.array(ivs)
            return np.column_stack([a[:,0].min(axis=0),a[:,1].max(axis=0)]).tolist()
        out['center' if p is None else str(p)]={'peak':ranges(peak),'window':ranges(area)}
    return out
