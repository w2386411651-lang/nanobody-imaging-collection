"""Compare whole-bone reader votes with two subregions, JCI207391 Fig. 7B.
Usage: python -B or_check.py path/to/pfbc.xlsx
Requires openpyxl. Extract anonymous counts only. No linkage by row order.
OR is a conditional model for readers, not an assumption about the study.
"""
from collections import Counter
from functools import lru_cache
from itertools import product, permutations
from pathlib import Path
from hashlib import sha256
from openpyxl import load_workbook
import json,sys

SOURCE='6194b05736ed650c38d328629bf7e665cb302cb7e2d2429996c08844b51d48c1'
FIELDS=['whole_all_yes_neither_part_all_yes','whole_unanimous_any_split',
        'whole_unanimous_head_split','whole_unanimous_body_split',
        'whole_unanimous_both_split','any_split_in_parts']
def check(ok):
    if not ok:raise ValueError('Unexpected data or failed logical check')

def hist(v,n=8):
    counts=Counter(v)
    return tuple(counts[i] for i in range(n))

def recode(h):
    return tuple(sum(v for i,v in enumerate(h) if i.bit_count()==j) for j in range(4))

def indicators(x,y,z,m):
    a=0<x<m
    b=0<y<m
    w=z in (0,m)
    return (z==m and x!=m and y!=m, w and (a or b), w and a,
            w and b, w and a and b, a or b)

def extrema(head,body,whole,mode='fixed'):
    """Exact marginal minima/maxima over nonnegative integer tables.
    fixed: bitwise OR with a common reader number in all three columns.
    counts: only the number of yes votes per record is retained. Reader
    identities are completely unconstrained, even for different records.
    """
    check(sum(head)==sum(body)==sum(whole)>0)
    if mode=='fixed':
        m=7
        allowed=lambda x,y,z:(x|y)==z
    elif mode=='counts':
        head,body,whole=map(recode,(head,body,whole))
        m=3
        allowed=lambda x,y,z:max(x,y)<=z<=x+y
    else:
        raise ValueError(mode)
    links=[(x,y,z) for x,y,z in product(range(m+1),repeat=3)
           if head[x] and body[y] and whole[z] and allowed(x,y,z)]
    scores={a:indicators(*a,m) for a in links}
    options={(k,i):tuple(L for L in links if L[k]==i) for k in range(3) for i in range(m+1)}
    def rem(v,i):return v[:i]+(v[i]-1,)+v[i+1:]
    @lru_cache(None)
    def go(h,b,w):
        if sum(h)==0:return ((0,0),)*len(FIELDS)
        # A feasible table must consume at least one unit from the
        # chosen occupied marginal cell. Branch over all such choices.
        pick=None
        for k,g in enumerate((h,b,w)):
            for i,n in enumerate(g):
                if not n:continue
                choices=tuple((x,y,z) for x,y,z in options[k,i] if h[x] and b[y] and w[z])
                if not choices:return None
                cost=(len(choices),-n)
                if pick is None or cost<pick[0]:pick=cost,choices
        lo=[sum(h)+1]*len(FIELDS)
        hi=[-1]*len(FIELDS)
        for x,y,z in pick[1]:
            tail=go(rem(h,x),rem(b,y),rem(w,z))
            if tail is None:continue
            for i,v in enumerate(scores[x,y,z]):
                lo[i]=min(lo[i],tail[i][0]+v)
                hi[i]=max(hi[i],tail[i][1]+v)
        return tuple(zip(lo,hi)) if hi[0]>=0 else None
    result=go(head,body,whole)
    go.cache_clear()
    if result is None:return None
    check(result[0]==result[4])
    check(result[5]==tuple(x+sum(whole[1:m]) for x in result[1]))
    return dict(zip(FIELDS,result))

def no_rule(h,b,w):
    # Frechet bounds on 3 events without the OR constraint. For a union
    # of two events use its minimum (maximum) to attain the lower (upper).
    n=sum(h)
    sh,sb,sw=[sum(a[1:-1]) for a in (h,b,w)]
    joint=lambda *args:(max(0,sum(args)-(len(args)-1)*n),min(args))
    return dict(zip(FIELDS,[joint(w[-1],n-h[-1],n-b[-1]),
        (max(0,max(sh,sb)-sw),min(n-sw,sh+sb)),joint(n-sw,sh),joint(n-sw,sb),
        joint(n-sw,sh,sb),(max(sh,sb),min(n,sh+sb))]))

def test():
    # Full row permutations on tiny artificial histograms.
    for h,b,w in [([0,2,4,6,7],[7,5,3,1,0],[7]*5),([0,0,4,6,7],[0,0,2,5,7],[0,0,6,7,7]),
                  ([3,4,6,7,1],[1,7,4,0,0],[3,7,6,7,1]),([1],[2],[4])]:
        for mode in ('fixed','counts','no_rule'):
            hh,bb,ww=h,b,w
            m=7
            if mode=='counts':
                m=3
                hh,bb,ww=([x.bit_count() for x in group] for group in (h,b,w))
            scores=[]
            for j,k in product(set(permutations(bb)),set(permutations(ww))):
                if mode=='fixed' and any((x|y)!=z for x,y,z in zip(hh,j,k)):continue
                if mode=='counts' and any(not max(x,y)<=z<=x+y for x,y,z in zip(hh,j,k)):continue
                scores.append(tuple(map(sum,zip(*(indicators(x,y,z,m) for x,y,z in zip(hh,j,k))))))
            target=dict(zip(FIELDS,[(min(a),max(a)) for a in zip(*scores)])) if scores else None
            hs=tuple(map(hist,(h,b,w)))
            got=no_rule(*hs) if mode=='no_rule' else extrema(*hs,mode)
            check(got==target)

def main(path):
    check(sha256(Path(path).read_bytes()).hexdigest()==SOURCE)
    book=load_workbook(path,read_only=True,data_only=False)
    counts=Counter()
    for s,a,b,c,p in book['Fig. 7B'].iter_rows(min_row=2,values_only=True):
        check(set([a,b,c])<={'yes','no'})
        counts[p,s,4*(a=='yes')+2*(b=='yes')+(c=='yes')]+=1
    book.close()
    out={}
    for prefix,main in [('Femoral','Femur'),('Humeral','Humerus')]:
        for name,pet,n in [('PFBC01','68Ga-BCMA PET/CT',53),('FDG','18F-FDG PET/CT',41)]:
            h,b,w=[tuple(counts[pet,k,t] for t in range(8)) for k in (prefix+'_head',prefix+'_body',main)]
            check(sum(h)==sum(b)==sum(w)==n)
            fixed=extrema(h,b,w,'fixed')
            flexible=extrema(h,b,w,'counts')
            free=no_rule(h,b,w)
            check(fixed is not None and flexible is not None)
            for k in FIELDS:
                check(free[k][0]<=flexible[k][0]<=fixed[k][0]<=fixed[k][1]<=flexible[k][1]<=free[k][1])
            out[name+'_'+main]=dict(n=n,whole_head_body_all_yes=[w[7],h[7],b[7]],
                OR_fixed=fixed,OR_counts_only=flexible,without_OR=free,
                head_split_by_reader_pair_12_13_23=[sum(h[i] for i in range(8) if bool(i&x)!=bool(i&y))
                                                         for x,y in [(4,2),(4,1),(2,1)]])
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    test()
    main(sys.argv[1])
