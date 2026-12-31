"""Interval order checks. All inequality tests use integers in 1/100 pixel units."""
from pathlib import Path
import json

# extra is in percentage points of a relative change, applied separately on x and y.
CASES={'base':('weak',12,0),'plus5':('weak',12,5),'plus10':('weak',12,10),
       'pad55':('weak',55,0),'wide':('wide',55,0),'color':('color',12,0),
       'disk':('disk',12,0),'disk55':('disk',55,0)}

def intervals(w,pad,extra):
    dx,dy=100*pad+2078*extra,100*pad+2160*extra  # round x error outward
    return [((l-2814)*100-dx,(r-2814)*100+dx,365550-b*100-dy,365550-t*100+dy)
            for x,y,col,l,r,t,b in w]

def certificates(adj):
    # Maximum bipartite matching on strict inequalities gives disjoint descending chains.
    n=len(adj)
    def visit(i,seen):
        for j in adj[i]:
            if j in seen:continue
            seen.add(j)
            if right[j]<0 or visit(right[j],seen):
                right[j]=i
                return True
        return False
    right=[-1]*n
    for i in range(n):visit(i,set())
    next_id={i:j for j,i in enumerate(right) if i>=0}
    chains=[]
    for i in range(n):
        if right[i]>=0 or i not in next_id:continue
        v=[i]
        while v[-1] in next_id:v.append(next_id[v[-1]])
        chains.append(v)
    # antichain certificate, via alternating paths
    reach={i for i in range(n) if i not in next_id}
    work=list(reach)
    blocked=set()
    while work:
        i=work.pop()
        for j in adj[i]:
            blocked.add(j)
            k=right[j]
            assert k>=0
            if k not in reach:
                work.append(k)
                reach.add(k)
    antichain=sorted(reach-blocked)
    assert sum(len(c)-1 for c in chains)==n-len(antichain)==len(next_id)
    return sorted(chains,key=lambda z:(-len(z),z)),antichain

def compute(s):
    rev=[[j for j,(l2,r2,b2,t2) in enumerate(s) if r<l2 and b>t2] for l,r,b,t in s]
    sign=[[j for j in row if s[i][2]>0>s[j][3]] for i,row in enumerate(rev)]
    chains,keep=certificates(rev)
    pairs,_=certificates(sign)
    return dict(n=len(s),rev_pairs=sum(map(len,rev)),omit=len(s)-len(keep),chains=chains,antichain=keep,
        sign_pairs=pairs,errors=len(pairs),up_down=[i for i,(l,r,b,t) in enumerate(s) if l>0>t],
        down_up=[i for i,(l,r,b,t) in enumerate(s) if r<0<b])

def stress(s):
    from fractions import Fraction as Q
    # Exact minimum L-infinity slack at which the strict inversion vanishes.
    gap={(i,j):min(Q(l2-r,4155),Q(b-t2,4320)) for i,(l,r,b,t) in enumerate(s)
         for j,(l2,r2,b2,t2) in enumerate(s) if r<l2 and b>t2}
    levels=sorted(set(gap.values())|{Q(0)})
    def cover(d,limit):
        adj=[[] for _ in s]
        for (i,j),w in gap.items():
            if w>d or (limit and w==d):adj[i].append(j)
        return certificates(adj)
    rows={}
    for k in (0,1,2,3,5,10,20):
        a,b=0,len(levels)-1
        while a<b:
            m=(a+b)//2
            if len(s)-len(cover(levels[m],False)[1])<=k:b=m
            else:a=m+1
        d=levels[a]
        chains=cover(d,True)[0]
        keep=cover(d,False)[1]
        assert len(s)-len(keep)<=k and (d==0 or sum(len(v)-1 for v in chains)>k)
        rows[str(k)]={'fraction_pp':[d.numerator,d.denominator],'chains':chains,'keep':keep}
    return rows

def fold(s):
    return [(l,r,-t,-b) for l,r,b,t in s]

def analysis(data):
    out={'cases':CASES,'panels':{},'stress':{},'decreasing':{}}
    for k,v in data.items():
        out['panels'][k]={name:compute(intervals(v['witnesses'][mark],pad,extra))
                          for name,(mark,pad,extra) in CASES.items()}
        s=intervals(v['witnesses']['weak'],12,0)
        out['stress'][k]=stress(s)
        out['decreasing'][k]=compute(fold(s))
    return out

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    w=json.loads(Path('witnesses.json').read_bytes())
    res=analysis(w)
    Path('results.json').write_bytes((json.dumps(res,separators=(',',':'))+'\n').encode())
    for off,panel in res['panels'].items():
        print(off,'case n pairs omit max_chain threshold_error +/- -/+')
        for k,z in panel.items():
            print(k,z['n'],z['rev_pairs'],z['omit'],max(map(len,z['chains']),default=0),
                z['errors'],len(z['up_down']),len(z['down_up']))
