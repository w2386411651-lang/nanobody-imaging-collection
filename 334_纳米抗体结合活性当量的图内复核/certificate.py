"""Construct alternative solutions and directly certify their assumptions."""
from itertools import product,combinations
import numpy as np
from order import options

def envelope(x,lo,inside=2):
    # Least weakly increasing concave majorant above the lowest standard.
    # Below it we require order only. Sorted ascending in equivalent levels.
    lo=lo.copy()
    lo[inside]=max(lo[:inside+1])
    m=np.maximum.accumulate(lo)
    for i,j,k in combinations(range(inside,len(x)),3):
        m[j]=max(m[j],lo[i]+(lo[k]-lo[i])*(x[j]-x[i])/(x[k]-x[i]))
    return m

def build(row,levels,ev,scale,anchor,rate,inside=2):
    idx=np.argsort(np.r_[levels,ev])
    x=np.r_[levels,ev][idx]
    assert len(x)==14 and x[2]==10 and np.min(np.diff(x))>0
    names=np.array([f'B{v}' for v in levels]+[f'E{j}' for j in range(1,9)])[idx].tolist()
    candidates=[]
    for (ib,b),(ic,c) in product(options(np.array(row['bands_B']),6),options(np.array(row['bands_C']),9)):
        a=np.vstack([b[::-1],c[1:]])[idx]
        if anchor:
            a[-1,0]=max(a[-1,0],c[0,0])
            a[-1,1]=min(a[-1,1],c[0,1])
        # Uniform relaxation of all signal bands. Subtract a positive
        # minimum slope to provide witnesses with strictly increasing values.
        y=envelope(x,a[:,0]-rate*x,inside)+rate*x
        delta=max(0.,float(max(y-a[:,1]))/2)
        signal=y-delta
        candidates.append(dict(required_px=delta*scale,order=names,level=x.tolist(),
            low=a[:,0].tolist(),high=a[:,1].tolist(),signal=signal.tolist(),
            standard_counts=ib,sample_counts=ic,rate=rate,anchor=anchor))
    return min(candidates,key=lambda w:w['required_px'])

def certify(rows,levels,ev,scale):
    out={}
    for value in ('printed',11,13,14,15,16,17.8,18.9,27.1):
        e=np.array(ev)
        if value!='printed':e[5]=value
        cases={}
        for name,anchor,rate,i in [('weak',False,0,2),('anchored',True,.01,2),('extended',True,.01,0)]:
            local={t:build(row,levels,e,scale,anchor,rate,i) for t,row in rows.items()}
            cases[name]=dict(minimum_extra_pixels=max(z['required_px'] for z in local.values()),
                             per_time=local)
        out[str(value)]=cases
    return out
