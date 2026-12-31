"""Finite-table certificates. Work internally in integer hundredths, output in percentage points."""
from pathlib import Path
from statistics import median,mean,correlation
from itertools import combinations,permutations
from decimal import Decimal
from functools import lru_cache
from collections import Counter
import math,sys,json,csv

def vals():
    def number(x):return None if x=='ND' else int(Decimal(x)*100)
    a=list(csv.reader(Path('table2b.csv').read_text().splitlines()))[1:]
    q={int(r[0]):tuple(map(number,r[1:])) for r in a}
    assert len(q)==10 and all(t[2] is not None for t in q.values())
    return q
data=vals()
whole=tuple(i for i,t in data.items() if None not in t)
active=tuple(i for i,t in data.items() if t[3] is not None)
def span(a):
    a=list(a)
    return [min(a),max(a)]
def summarize(rows):
    d=[(data[i][2]-data[i][3])/100 for i in rows]
    return dict(n=len(d),mean=mean(d),med=median(d),mae=mean(map(abs,d)),above=sum(v>0 for v in d),below=sum(v<0 for v in d),
                 r=correlation(*zip(*[(data[i][2],data[i][3]) for i in rows])))
def order(pairs):
    counts=Counter(((a-u)*(b-v)>0)-((a-u)*(b-v)<0) for (a,b),(u,v) in combinations(pairs,2))
    return [counts[1],counts[-1],counts[0]]
def pairs(rows,i,j):
    return [(data[k][i],data[k][j]) for k in rows]
def missing():
    # A single unobserved activity can alter order only at another observed activity.
    obs=[t for t in data.values() if t[3] is not None]
    unknown,=[t[2] for t in data.values() if t[3] is None]
    dif=[t[2]-t[3] for t in obs]
    assert unknown==9340
    y=sorted(set([0,10000]+[q[3] for q in obs]))
    choices=y+[(a+b)/2 for a,b in zip(y,y[1:])]
    orders=[order(pairs(active,2,3)+[(unknown,q)]) for q in choices]
    return dict(unknown_cd=unknown/100,mean=[mean(dif+[unknown-q])/100 for q in (10000,0)],
       median=[median(dif+[unknown-q])/100 for q in (10000,0)],
       median_unrestricted=[v/100 for v in (mean(sorted(dif)[3:5]),mean(sorted(dif)[4:6]))],
       zero_mean_at=(unknown+sum(dif))/100,reverse_count=span(t[1] for t in orders),
       possible_rank_counts=sorted([list(r) for r in set(map(tuple,orders))]))
def centre(rows,dimensions):
    # Minimax error is half of the largest inverted response difference.
    gaps=[]
    for i,j in permutations(rows,2):
        a,b=data[i],data[j]
        if all(a[k]<=b[k] for k in dimensions):
            gaps.append((a[3]-b[3],i,j))
    worst=max([0]+[d for d,i,j in gaps])
    return dict(n=len(rows),comparable=len(gaps),reverse=sum(d>0 for d,i,j in gaps),
                edge=[(i,j) for d,i,j in gaps if d==worst and d>0],radius=worst/200)
def ensemble(rows,cd_pad=0,tpad=False):
    # Inversions forced by non-overlapping input intervals.
    out=[]
    for i,j in permutations(rows,2):
        x,h,y,z=data[i]
        u,k,v,w=data[j]
        if x+(h if tpad else 0)<=u-(k if tpad else 0) and y+cd_pad<=v-cd_pad and z>w:
            out.append((i,j,z-w))
    return out
def disjoint(rows,edges,act_pad):
    # Disjoint inversions, summed once per row, certify a lower bound on MAE.
    @lru_cache(None)
    def match(s):
        if len(s)<2:return (0,())
        i=min(s)
        best=match(s-{i})
        for a,b,v in edges:
            if i in (a,b) and {a,b}<=s:
                cost,wit=match(s-{a,b})
                best=max(best,(cost+max(0,v-2*act_pad),wit+((a,b),)))
        return best
    total,w=match(frozenset(rows))
    return dict(sum_bound=total/100,mean_bound=total/100/len(rows),disjoint_edges=w)

def precedes(rows,field,uncertainty):
    # All centers distinct for each input in the common set.
    return {(i,j) for i,j in permutations(rows,2)
       if data[i][field]+uncertainty(i)<=data[j][field]-uncertainty(j)}
def extensions(rows,edges):
    if not rows:
        yield ()
        return
    for i in sorted(rows):
        if not any((j,i) in edges for j in rows):
            for ext in extensions(rows-{i},edges):
                yield (i,)+ext
def acyclic(rows,edges):
    left=set(rows)
    while left:
        roots={i for i in left if not any((j,i) in edges for j in left)}
        if not roots:return False
        left-=roots
    return True
def best_radius(rows,cd_pad,temperature):
    # Enumerate admissible T orders. For a radius R, each response inversion >2R
    # surviving a T order requires a strictly opposite CD order.
    t=precedes(rows,0,lambda i:data[i][1] if temperature else 0)
    c=precedes(rows,2,lambda i:cd_pad)
    possible=sorted({0}|{abs(data[i][3]-data[j][3]) for i,j in combinations(rows,2)})
    orders=list(extensions(set(rows),t))
    def can(twoR):
        for orderT in orders:
            additional={(j,i) for i,j in combinations(orderT,2) if data[i][3]-data[j][3]>twoR}
            if acyclic(rows,c|additional):return True
        return False
    lo,hi=-1,len(possible)-1
    while hi>lo+1:
        mid=(lo+hi)//2
        if can(possible[mid]):hi=mid
        else:lo=mid
    assert can(possible[hi]) and (hi==0 or not can(possible[hi-1]))
    return possible[hi]/200,len(orders)

def uncertainty():
    # Evaluate stresses and every breakpoint at which two CD intervals first touch.
    events=sorted({abs(data[i][2]-data[j][2])//2 for i,j in combinations(whole,2)})
    grid=sorted({0,5,50,100,185,186,200,300,500,1000,1480,1481,1500,2000}|
          set(events)|{k+1 for k in events})
    out=[]
    for dx in grid:
        val,k=best_radius(whole,dx,True)
        forced=ensemble(whole,dx,True)
        lower=max([0]+[v/200 for a,b,v in forced])
        assert lower<=val+1e-10
        out.append(dict(cd=dx/100,orders=k,forced=lower,exact=val,
              activity5=max(0,val-5),disjoint=disjoint(whole,forced,0)['mean_bound']))
    return out

def main():
    assert len(active)==9 and len(whole)==8
    assert all(len(set(data[i][j] for i in whole))==8 for j in (0,2))
    diff=summarize(active)
    listed=[summarize(s) for s in combinations(active,8)]
    loo={s:span(q[s] for q in listed) for s in ('mean','med','mae','r')}
    vals=[(data[i][2]-data[i][3],55 if data[i][3]==10000 else 10) for i in active]
    rounded={label:[agg([f(d+s*h)/100 for d,h in vals]) for s in [-1,1]]
      for label,agg,f in [('med',median,float),('mean',mean,float)]}
    rounded['mae']=[mean((abs(d)+s*h)/100 for d,h in vals) for s in [-1,1]]
    base={label:centre(whole,fields) for label,fields in [('T',[0]),('CD',[2]),('both',[0,2])]}
    delete={}
    for drop in (1,2,3):
        c=Counter(centre(u,[0,2])['radius'] for u in combinations(whole,len(whole)-drop))
        delete[str(drop)]={str(k):v for k,v in sorted(c.items())}
    bypair={}
    for label,i,j in [('T_CD',0,2),('T_A',0,3),('CD_A',2,3)]:
        sel=[r for r in data if None not in (data[r][i],data[r][j])]
        bypair[label]=dict(rows=len(sel),ordering=order(pairs(sel,i,j)),r=correlation(*zip(*pairs(sel,i,j))),
             common_order=order(pairs(whole,i,j)),common_r=correlation(*zip(*pairs(whole,i,j))))
    m=uncertainty()
    assert best_radius(whole,0,False)[0]==base['both']['radius']
    out=dict(gap=diff,rounded=rounded,gap_common=summarize(whole),gap_loo=loo,nd=missing(),correlations=bypair,
      central=base,CD_only_available=centre(active,[2]),delete=delete,stress=m,
      guaranteed_mae=disjoint(whole,ensemble(whole),0),
      guaranteed_mae_stress=disjoint(whole,ensemble(whole,100,True),500))
    return (json.dumps(out,indent=2)+'\n').encode()

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    result=main();p=Path('bounds.json')
    if '--write' in sys.argv:p.write_bytes(result)
    else:assert json.loads(p.read_bytes())==json.loads(result)
    print('PASS | exact order, deletion checks and interval sensitivity')
