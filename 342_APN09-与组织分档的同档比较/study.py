"""APN09 aggregate analysis. Run with ordinary Python, no network needed."""
from pathlib import Path
import argparse
from itertools import product,permutations
from fractions import Fraction as F
from functools import lru_cache
import json
import source as s
from source import P,N,MIS,levels,require
from allocation import rank_u,support,summarize,tie_band

ROOT=Path(__file__).resolve().parent
CHECK=ROOT/'results.json'
H=levels()
R=sum(P)
C=sum(N)
M=R*C


@lru_cache(None)
def area_range(value,m=M,strict=False):
    # Nearest hundredth, lower end inclusive. No borderline cases at m=378.
    step=1 if strict else 2
    scores=[F(i,step) for i in range(step*m+1)
            if (2*value-1)*m*step<=200*i<(2*value+1)*m*step]
    return min(scores),max(scores)


def tissue(p=P,n=N):
    fixed=sum(a*sum(n[:i]) for i,a in enumerate(p))
    inside=sum(a*b for a,b in zip(p,n))
    return fixed+F(inside,2),fixed+inside


def top(hist,k):
    """All possible tie-breaks, then the mean after uniform tie-breaking."""
    taken=0
    for a,b in reversed(hist):
        if k<=a+b and a+b:
            return [taken+max(0,k-b),taken+min(k,a),str(taken+F(a*k,a+b))]
        taken+=a
        k-=a+b
    raise ValueError(k)


def fdg_quota(k):
    # For a strict order with h cases among the first k, internal inversions
    # in each half can change U by unit steps through this entire interval.
    a,b=area_range(68,strict=True)
    u=[h for h in range(max(0,k-C),min(k,R)+1)
       if h*(C-k+h)<=b and M-(k-h)*(R-h)>=a]
    # Uniformly breaking ties preserves the mean U. Linear interpolation
    # on adjacent h gives conservative bounds for the mean top-k count.
    low,high=area_range(68)
    hvalues=range(max(0,k-C),min(k,R)+1)
    mi=lambda h:h*(C-k+h)
    ma=lambda h:M-(k-h)*(R-h)
    a=next(h for h in hvalues if ma(h)>=low)
    b=max(h for h in hvalues if mi(h)<=high)
    x=a if a==hvalues.start else a-(ma(a)-low)/(ma(a)-ma(a-1))
    y=b if b==hvalues.stop-1 else b+(high-mi(b))/(mi(b+1)-mi(b))
    return [min(u),max(u),str(x),str(y)]


def cut(v,k,reverse=False):
    z=list(v)
    for j in (reversed(range(len(z))) if reverse else range(len(z))):
        q=min(k,z[j])
        z[j]-=q
        k-=q
    return tuple(z)


def deletion(hist=H,p=P,n=N):
    # Minimum retained image U and maximum retained tissue U are jointly
    # attainable: corresponding strata may be assigned to the dropped bars.
    im_r,im_n=zip(*hist)
    out=[]
    for r,b in product(range(sum(p)),range(sum(n))):
        m=(sum(p)-r)*(sum(n)-b)
        g=tuple(zip(cut(im_r,r,True),cut(im_n,b)))
        q=rank_u(g)[0]
        t,u=tissue(cut(p,r),cut(n,b,True))
        out.append([r,b,m,str(q),str(q-t),str(q-u)])
    return out


def changes(p=P,n=N):
    # Minimum count of completely unrestricted category reassignments.
    # A moved MPR is most helpful at the top and a non-MPR at the bottom.
    out=[]
    for k in range(0,8):
        scores=[]
        for a in range(k+1):
            x=list(cut(p,a))
            y=list(cut(n,k-a,True))
            x[-1]+=a
            y[0]+=k-a
            scores.append(tissue(x,y))
        out.append([str(max(x for x,y in scores)),max(y for x,y in scores)])
    return out


def selection():
    u=rank_u(H)[0]
    fdg=area_range(68)
    all_n=tuple(a+b for a,b in zip(N,MIS))
    grouped,best=tissue(P,all_n)
    m=R*sum(all_n)
    full={}
    for k in range(10):
        # k of 9 abstract missing labels positive. k=0 also evaluates
        # the distinct event "had surgery and MPR".
        total=(R+k)*(C+9-k)
        extra=total-M
        full[k]=[total,str((u-fdg[1]-extra)/total),str((u-fdg[0]+extra)/total)]
    return dict(grade_totals_missing=MIS,composite_pairs=m,
          tissue_U=[str(grouped),str(best)],image_U=[str(u),str(u+m-M)],
          composite_delta_vs_grade=[str((q-grouped)/m) for q in [u,u+m-M]],
          composite_delta_vs_refinement=[str((q-best)/m) for q in [u,u+m-M]],
          extra_U_to_tie=[str(grouped-u),str(best-u)],by_hypothetical_positive_count=full,
          fdg_extra_credit_to_tie=[str(u-x) for x in reversed(fdg)],
          fdg_delta_partial=[[k,str((u-fdg[1]-k*R)/(M+k*R)),str((u-fdg[0]+k*R)/(M+k*R))] for k in range(10)])


def study():
    base=rank_u(H)
    require(base==(F(665,2),326,13),'Check bar estimates')
    order_scores=[]
    for ix in permutations(range(3)):
        order_scores.append(tissue(tuple(P[i] for i in ix),tuple(N[i] for i in ix))[1])
    require(max(order_scores)==306,'Grade order')
    quota=[]
    for k in range(1,41):
        quota.append([k,top(H,k),top(list(zip(P,N)),k),fdg_quota(k),
                      top(levels(-6),k)[:2],top(levels(6),k)[:2]])
    limit={}
    for label,h,free in [('figure',H,False),('hidden_ties_and_abstract',H,True),
                         ('low4',levels(-4),False),('low6',levels(-6),False),('high4',levels(4),False)]:
        z=support(h,free=free,band=tie_band(h) if free else None)
        limit[label]=summarize(z)
    out=dict(figure_U=str(base[0]),strict_wins=base[1],tied=base[2],losses=M-sum(base[1:]),
          printed_U={str(x):[str(q) for strict in [False,True] for q in area_range(x,strict=strict)] for x in (88,68)},
          best_by_grade_order=order_scores,within=limit,
          stress=[[e,*[str(rank_u(levels(q))[0]) for q in (-e,e)]] for e in range(1,21)],
          quotas=quota,delete=deletion(),regrade=changes(),selection=selection())
    out['delete_summary_only']=[]
    for i,j,m,*_ in out['delete']:
        # Only rounded AUC summaries. Dropping high-ranked cases and
        # low-ranked controls removes at most M-m concordances.
        lower=max(0,area_range(88)[0]-M+m)-min(m,area_range(68)[1])
        out['delete_summary_only'].append([i,j,m,str(lower)])
    return json.loads(json.dumps(out))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pdf',type=Path)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    if args.pdf:
        s.check(args.pdf)
    result=study()
    if args.write:
        CHECK.write_text(json.dumps(result,indent=1,ensure_ascii=False)+'\n',encoding='utf8')
    require(json.loads(CHECK.read_text(encoding='utf8'))==result,'Output mismatch')
    print('PASS: entire aggregate result')
    print(result['within']['hidden_ties_and_abstract'])
