"""Check if the printed E levels admit ordered readings within visible ink.
A constructive feasibility test, not a fit of the biological measurements."""
import itertools as it
import numpy as np
from optical import runs,units

def intervals(trace,t):
    if t==350:
        a,b,_=trace.pair(t)
        return np.array([units(np.maximum(trace.ink[a][:,1],trace.ink[b][:,1]),trace.axis['y']),
                         units(np.minimum(trace.ink[a][:,0],trace.ink[b][:,0]),trace.axis['y'])]).T
    x=round(trace.xy(t))
    u=trace.a if t>150 else (210 if trace.id=='B' else 770)
    z=runs(trace.g[u:trace.b,x]<trace.cut,u)
    return units(np.array(z)[:,::-1],trace.axis['y'])

def options(bands,n):
    # Start with uppermost band containing the unresolved responses.
    for cut in reversed(list(it.combinations(range(1,n),len(bands)-1))):
        counts=np.diff([0,*cut,n])
        yield counts.tolist(),np.repeat(bands,counts,axis=0)

def solve(lo,hi,gap=1e-5):
    # level order is fixed. The running maximum gives the smallest feasible
    # increasing sequence. Average it and the largest feasible sequence.
    shifts=gap*np.arange(len(lo))
    small=np.maximum.accumulate(lo-shifts)+shifts
    large=np.minimum.accumulate((hi-shifts)[::-1])[::-1]+shifts
    if (small>hi).any():return None
    return (small+large)/2

def joint(B,C,levels,e,t):
    b,c=intervals(B,t),intervals(C,t)
    lab=np.r_[levels[::-1],e]
    idx=np.argsort(lab)
    names=[f'B{i}' for i in levels[::-1]]+[f'E{i}' for i in range(1,9)]
    result=dict(bands_B=b.tolist(),bands_C=c.tolist(),levels=lab[idx].tolist(),
                ordered=[names[j] for j in idx],cases={})
    for pad in (0,1,2,4,8):
        n,total,witness=0,0,None
        for (ib,r),(ic,q) in it.product(options(b,6),options(c,9)):
            total+=1
            # q[0] is the untreated comparator, not one of the E observations.
            a=np.vstack([r,q[1:]])[idx]
            lo=a[:,0]-pad/abs(B.axis['y'][1]);hi=a[:,1]+pad/abs(B.axis['y'][1])
            y=solve(lo,hi)
            if total==1:
                cap=min((hi[j]-lo[i])/(j-i) for j in range(1,len(lo)) for i in range(j))
                if cap>0:y=solve(lo,hi,0.95*cap)
                witness=dict(multiplicity_B=ib,multiplicity_C=ic,lo=lo.tolist(),hi=hi.tolist(),
                             max_min_gap=float(cap),example=None if y is None else y.tolist())
            if y is not None:n+=1
        result['cases'][str(pad)]=dict(passed=n,possibilities=total,upper_merge=witness)
    return result

def brackets(rows,levels,px_per_ru,allow_any=False):
    """All 3003 interleavings with fixed within-series order.
    An increasing map is allowed to differ at the five horizontal positions.
    No E value is required here. Rank k counts standards below a sample."""
    slots=np.array(list(it.combinations(range(14),6)))
    flag=np.zeros((len(slots),14),bool)
    np.put_along_axis(flag,slots,True,axis=1)
    ranks=flag.cumsum(1)
    samples=ranks[~flag].reshape(-1,8)[:,::-1]
    seq=np.where(flag,ranks-1,6+np.arange(14)-ranks)
    ans={}
    for pad in ('0','2','4','8','10','11'):
        shifts=np.arange(14)*1e-5
        keep=np.ones(len(slots),bool)
        for row in reversed(list(rows.values())):
            cand=seq[keep]
            works=np.zeros(len(cand),bool)
            for (_,b),(_,c) in it.product(options(np.array(row['bands_B']),6),
                                         options(np.array(row['bands_C']),9)):
                band=np.vstack([b[::-1],c[:0:-1]])
                lo=band[:,0][cand]-int(pad)/px_per_ru
                hi=band[:,1][cand]+int(pad)/px_per_ru
                works |= (np.maximum.accumulate(lo-shifts,axis=1)+shifts<=hi).all(1)
                if not allow_any or works.all():break
            keep[keep]=works
        ok=samples[keep]
        ans[pad]=dict(total=int(keep.sum()),ranks=[np.unique(col).tolist() for col in ok.T],
                      examples=ok.tolist())
    return ans
