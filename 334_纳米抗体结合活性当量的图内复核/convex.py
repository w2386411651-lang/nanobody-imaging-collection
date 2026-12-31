"""Shape restrictions for graphical calibration on the positive standard domain."""
import numpy as np
from itertools import combinations,product
from order import options
from optical import runs,units

def merge(seq):
    out=[]
    for a,b in sorted(seq):
        if b<a-1e-9:continue
        if not out or out[-1][1]+1e-8<a:out.append([float(a),float(b)])
        else:out[-1][1]=max(out[-1][1],float(b))
    return out

def intersect(series):
    cur=series[0]
    for z in series[1:]:
        cur=merge([(max(a,c),min(b,d)) for (a,b),(c,d) in product(cur,z)])
    return cur

def slack(x,band):
    """Chord constraints for concave signals. Each row is one assignment."""
    lo,hi=band[:,:,0],band[:,:,1]
    i,j,k=np.asarray(list(combinations(range(len(x)),3))).T
    return hi[:,j]*(x[k]-x[i])-lo[:,i]*(x[k]-x[j])-lo[:,k]*(x[j]-x[i])

def monotone(band):
    return (np.maximum.accumulate(band[:,:,0],axis=1)<=band[:,:,1]+1e-10).all(1)

def feasible(x,band):
    idx=np.argsort(x)
    return monotone(band[:,idx]) & (slack(x[idx],band[:,idx])>=-1e-9).all(1)

def projection(levels,b,y):
    """Insert a response band at all possible interior ranks. Each chord
    inequality is affine in the unknown level when its rank is fixed."""
    out=[[] for _ in range(len(b))]
    for i in range(1,len(levels)):
        a,h=levels[i-1:i+1]
        d=np.concatenate([b[:,:i],y[:,None],b[:,i:]],axis=1)
        left=slack(np.insert(levels,i,a),d)
        right=slack(np.insert(levels,i,h),d)
        slope=right-left
        candidate=monotone(d)&(np.maximum(left,right)>=-1e-9).all(1)
        cross=np.divide(-left,slope,out=np.zeros_like(slope),where=abs(slope)>1e-10)
        low=np.max(np.where(slope>1e-10,cross,0.),axis=1).clip(min=0.)
        high=np.min(np.where(slope< -1e-10,cross,1.),axis=1).clip(max=1.)
        for j in np.flatnonzero(candidate & (low<=high+1e-10) & (high>1e-10) & (low<1-1e-10)):
            out[j].append([float(a+(h-a)*low[j]),float(a+(h-a)*high[j])])
    # exact coincidences require overlapping bands
    for i,v in enumerate(levels):
        z=b.copy()
        z[:,i,0]=np.maximum(z[:,i,0],y[:,0])
        z[:,i,1]=np.minimum(z[:,i,1],y[:,1])
        for j in np.flatnonzero(feasible(levels,z)):
            out[j].append([float(v),float(v)])
    return [merge(z) for z in out]

def read_row(row,levels,e,pad,scale):
    bset=[b[::-1] for _,b in options(np.array(row['bands_B']),6)]
    cset=[c[1:] for _,c in options(np.array(row['bands_C']),9)]
    both=list(product(bset,cset))
    eps=np.array([-pad,pad])/scale
    b=np.array([v for v,_ in both])+eps
    c=np.array([v for _,v in both])+eps
    base=feasible(levels,b)
    # E7 and E8 only have to be ordered below the lowest standard.
    full=np.concatenate([b,c[:,:6]],axis=1)
    full[:,0,0]=np.maximum(full[:,0,0],c[:,6:,0].max(1))
    ok=feasible(np.r_[levels,e[:6]],full)&monotone(c[:,6:][:,::-1])
    fixed=np.r_[levels,e[:5]]
    idx=np.argsort(fixed)
    rr6=projection(fixed[idx],full[:,idx],c[:,5])
    held=merge([q for i,r in enumerate(rr6) if monotone(c[:,6:][:,::-1])[i] for q in r])
    extra=np.r_[levels,e[:5],e[6:]]
    exidx=np.argsort(extra)
    z=np.concatenate([b,c[:,:5],c[:,6:]],axis=1)
    # Extend the same curvature restriction to the two lowest E levels.
    ex=projection(extra[exidx],z[:,exidx],c[:,5])
    extended=merge([u for r in ex for u in r])
    ranges=[]
    for y in c.transpose(1,0,2):
        rr=projection(levels,b,y)
        below=b.copy()
        below[:,0,0]=np.maximum(below[:,0,0],y[:,0])
        above=b.copy()
        above[:,-1,1]=np.minimum(above[:,-1,1],y[:,1])
        ranges.append(dict(top=rr[0],any=merge([q for r in rr for q in r]),
                      can_be_at_or_below_10=bool(feasible(levels,below).any()),
                      can_be_at_or_above_100=bool(feasible(levels,above).any())))
    return dict(possibilities=len(b),standards_top=bool(base[0]),standards_count=int(base.sum()),
                all_E_top=bool(ok[0]),all_E_count=int(ok.sum()),single=ranges,held=held,extended=extended)

def local(trace,t,pad):
    x=trace.xy(t)
    z=int(np.floor(x-pad-1));h=int(np.ceil(x+pad+1))
    if t==350:
        z=min(z,trace.blind[0]);h=max(h,trace.blind[1])
    rows=[]
    for j in range(z,h+1):
        if trace.blind[0]<j<trace.blind[1]:continue
        top=trace.a if t>150 else (210 if trace.id=='B' else 770)
        r=runs(trace.g[top:trace.b,j]<trace.cut,top)
        assert len(r)>=3
        rows.append(r[::-1][:3])
    y=np.array(rows)
    upper=units(y[:,:,0].min(0)-pad-1,trace.axis['y'])
    lower=units(y[:,:,1].max(0)+pad+1,trace.axis['y'])
    return np.stack([lower,upper],axis=1)

def assess(rows,levels,e,B,C):
    all_runs={}
    for p in (0,1,2,4,8):
        by={t:read_row(r,levels,e,p,abs(B.axis['y'][1])) for t,r in rows.items()}
        common={k:[intersect([r['single'][i][k] for r in by.values()]) for i in range(8)]
                for k in ('top','any')}
        small={}
        for t in rows:
            u=local(B,t,p)
            v=local(C,t,p)[2]
            r=projection(levels[:3],u[None,:,:],v[None,:])[0]
            small[t]=dict(low_three=u.tolist(),sample=v.tolist(),within=r,
                          below_possible=bool(v[0]<=u[0,1]),above_possible=bool(v[1]>=u[2,0]))
        held=intersect([v['held'] for v in by.values()])
        extended=intersect([v['extended'] for v in by.values()])
        all_runs[str(p)]=dict(per_time=by,common_in_range=common,xy_sixth=small,held=held,
                    xy_common=intersect([v['within'] for v in small.values()]),extended=extended)
    return all_runs
