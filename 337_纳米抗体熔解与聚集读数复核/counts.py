"""Closed intervals, in exact rational degrees. All outputs count unordered pairs."""
from fractions import Fraction as F
from itertools import combinations
from math import inf

def band(x, h=0):
    if x is None:
        return -inf,inf
    lo,hi=x if isinstance(x,tuple) else (x,x)
    return lo-h, hi+h

def compare(x,y):
    if x[1]<y[0]: return -1
    if y[1]<x[0]: return 1
    if x[0]==x[1]==y[0]==y[1]: return 0
    return None

def classify(a,b):
    x,y=[compare(u,v) for u,v in zip(a,b)]
    if 0 in (x,y):return 'tied'
    if x is None or y is None:return 'unknown'
    return 'same' if x==y else 'reverse'

def counts(bands, detailed=True):
    n=len(bands)
    out=dict(n=n,total=n*(n-1)//2,same=0,reverse=0,tied=0,unknown=0)
    degree=[0]*n
    for i,j in combinations(range(n),2):
        flag=classify(bands[i],bands[j])
        out[flag]+=1
        if flag=='reverse':
            degree[i]+=1
            degree[j]+=1
    assert sum(out[k] for k in ('same','reverse','tied','unknown'))==out['total']
    if detailed:
        out['involved']=sum(d>0 for d in degree)
        out['leave_one_out']=[out['reverse']-max(degree),out['reverse']-min(degree)]
    return out

def widen(rows,h=0,base=(0,0)):
    return [tuple(band(x,r+h) for x,r in zip(row,base)) for row in rows]

def breakup(rows):
    # Per-comparison radius below which a strict reverse persists.
    ds=[]
    for a,b in combinations(widen(rows),2):
        if classify(a,b)!='reverse':continue
        ds.append(min(max(u[0]-v[1],v[0]-u[1]) for u,v in zip(a,b))/2)
    return sorted(ds)

def report(rows,digits=(F('0.05'),F('0.05'))):
    vals={k:counts(widen(rows,F(h),digits if rnd else (0,0)))
          for k,h,rnd in [('center',0,0),('round',0,1),('half','0.5',0),('one',1,0),
                          ('half_round','0.5',1),('one_round',1,1)]}
    ds=breakup(rows)
    for key,h in [('center',0),('half',F('0.5')),('one',1)]:
        assert sum(r>h for r in ds)==vals[key]['reverse']
    vals['radius_sup']=float(max(ds)) if ds else None
    return vals
