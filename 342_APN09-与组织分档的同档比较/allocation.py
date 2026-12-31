"""Exact support of grade-specific losses via packed sets of triples."""
from itertools import product
from functools import lru_cache
from fractions import Fraction as F
from collections import defaultdict
from source import P,N,levels,require


@lru_cache(None)
def parts(k):
    return tuple((i,j,k-i-j) for i in range(k+1) for j in range(k-i+1))


@lru_cache(None)
def blocks(a,b,free):
    """All allocations with doubled global and grade-specific losses.
    Split a printed tie into any ordered sequence of sub-ties if free."""
    out=set()
    for r,s in product(parts(a),parts(b)):
        out.add((r+s,a*b,tuple(i*j for i,j in zip(r,s))))
    if free and a*b:
        for r,s in product(range(a+1),range(b+1)):
            if r+s==0 or r+s==a+b:continue
            for u,g,z in blocks(r,s,False):
                for v,h,w in blocks(a-r,b-s,True):
                    step=tuple(i+j for i,j in zip(u,v))
                    loss=tuple(z[i]+w[i]+2*u[i]*v[i+3] for i in range(3))
                    out.add((step,g+h+2*r*(b-s),loss))
    return tuple(out)


def support(hist,p=P,n=N,free=False,band=None):
    cap=p+n
    sizes=tuple(2*a*b+1 for a,b in zip(p,n))
    stride=(1,sizes[0]*sizes[2],sizes[0])
    # One bit per possible (loss grade 0, grade 1, grade 2).
    states={((0,)*6,0):1}
    remaining=sum(2*a*b for a,b in hist)
    for a,b in hist:
        remaining-=2*a*b
        nxt=defaultdict(int)
        for step,g,loss in blocks(a,b,free):
            i,j,k,u,v,w=step
            const=loss[0]+loss[1]*stride[1]+loss[2]*stride[2]
            for (old,h),mask in states.items():
                if band and (g+h>band[1] or g+h+remaining<band[0]):continue
                x,y,z,l,m,o=old
                if (x+i>cap[0] or y+j>cap[1] or z+k>cap[2] or
                    l+u>cap[3] or m+v>cap[4] or o+w>cap[5]):continue
                key=((x+i,y+j,z+k,l+u,m+v,o+w),g+h)
                shift=const+2*(x*u+y*v*stride[1]+z*w*stride[2])
                nxt[key]|=mask<<shift
        states=nxt
    masks=0
    for (old,h),mask in states.items():
        require(old==cap,'Inconsistent outcome counts')
        masks|=mask
    require(masks,'No feasible assignment')
    pts=set()
    while masks:
        low=masks&-masks
        idx=low.bit_length()-1
        d1,t=divmod(idx,stride[1])
        d2,d0=divmod(t,stride[2])
        pts.add((d0,d1,d2))
        masks^=low
    return pts

def summarize(pts,p=P,n=N):
    size=tuple(x*y for x,y in zip(p,n))
    def span(values):
        v=list(values)
        return [str(min(v)),str(max(v))]
    credit=[tuple(F(2*m-x,2) for m,x in zip(size,t)) for t in pts]
    auc=[tuple(c/m for c,m in zip(t,size)) for t in credit]
    return dict(distinct_triples=len(pts),all_U=span(map(sum,credit)),
            positive_levels_U=span(t[1]+t[2] for t in credit),
            grade_U=[span(t) for t in zip(*credit)],
            macro_auc=span(sum(t)/3 for t in auc),
            case_weighted_auc=span(sum(x*y for x,y in zip(t,p))/sum(p) for t in auc),
            control_weighted_auc=span(sum(x*y for x,y in zip(t,n))/sum(n) for t in auc),
            max_grade_auc=span(max(t) for t in auc),
            max_positive_grade_auc=span(max(t[1:]) for t in auc),
            above_half_patterns=sorted({''.join('+' if x>F(1,2) else '.' for x in t) for t in auc}))

def rank_u(hist):
    down=tie=win=0
    for a,b in hist:
        win+=a*down
        down+=b
        tie+=a*b
    return F(win)+F(tie,2),win,tie

def tie_band(hist):
    u,win,tie=rank_u(hist)
    pairs=sum(a for a,b in hist)*sum(b for a,b in hist)
    valid=[i for i in range(2*tie+1) if 175*pairs<=100*(2*(win+tie)-i)<177*pairs]
    return min(valid),max(valid)

if __name__=='__main__':
    from time import perf_counter
    hist=levels()
    print(rank_u(hist),tie_band(hist))
    for h,free in [(hist,False),(levels(-4),False),(levels(-6),False),(hist,True)]:
        start=perf_counter()
        pts=support(h,free=free,band=tie_band(h) if free else None)
        print(f'{perf_counter()-start:.3f}',free,summarize(pts),flush=True)
