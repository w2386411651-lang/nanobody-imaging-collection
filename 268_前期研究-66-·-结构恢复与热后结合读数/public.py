"""Reanalysis of published aggregate measurement tables only."""
import csv, math, statistics as st, itertools as it
from pathlib import Path
from typing import NamedTuple
from functools import lru_cache
ROOT=Path(__file__).resolve().parent
def read(name):
    with (ROOT/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def fmt(x):
    if isinstance(x,float):return '0' if abs(x)<1e-10 else format(x,'.11g')
    return str(x)
def save(name,head,rows):
    with (ROOT/(name+'.csv')).open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head.split())
        for row in rows:
            assert len(row)==len(head.split()),row
            w.writerow(list(map(fmt,row)))
class Item(NamedTuple):
    key:str
    t:float
    s:float
    y:float
    pm:float
def num(z):return None if z=='ND' else float(z)
def table(letter):
    return [Item(letter+r['row'],num(r['tm']),num(r['cd_percent']),num(r['activity_percent']),num(r['tm_plusminus'])) for r in read('source/'+letter.lower())]
a,b=table('A'),table('B')
assert a[0][1:]==b[5][1:]
A=[i for i in a if None not in i]
B=[i for i in b if None not in i and i.key!='B6']
data=A+B
assert (len(A),len(B))==(8,4)
M=['K','T','S','TS']
def le(i,j,k):
    return ('T' not in k or i.t<=j.t) and ('S' not in k or i.s<=j.s)
def error(tr,k):
    return max(i.y-j.y for i in tr for j in tr if le(i,j,k))/2
def envelope(tr,te,k,cap=100,e=None):
    if e is None:e=error(tr,k)
    v=[]
    for q in te:
        l=max([0]+[i.y-e for i in tr if le(i,q,k)])
        u=min([cap]+[i.y+e for i in tr if le(q,i,k)])
        assert l<=u+1e-8
        v.append((round(l,10),round(u,10)))
    return v
def at(v,z=.5):
    return [l+(u-l)*z if math.isfinite(u) else math.inf for l,u in v]
def linear(tr,te,k,cap):
    mu=st.fmean(i.y for i in tr)
    x=st.fmean(i.t for i in tr);z=st.fmean(i.s for i in tr)
    v=[(i.t-x,i.s-z,i.y-mu) for i in tr]
    p,q,r,f,g=[sum(t[i]*t[j] for t in v) for i,j in ((0,0),(1,1),(0,2),(1,2),(0,1))]
    if k=='TS':
        assert p*q-g*g>1e-7
        c,d=(q*r-g*f)/(p*q-g*g),(p*f-g*r)/(p*q-g*g)
    elif k=='T':c,d=r/p,0
    else:c,d=0,f/q
    return [min(cap,max(0,mu+c*(i.t-x)+d*(i.s-z))) for i in te]
def pred(tr,te,k,cap=100):
    if k=='project':
        return [max(l,min(u,q.s)) for (l,u),q in zip(envelope(tr,te,'TS',cap),te)]
    if k in M:return at(envelope(tr,te,k,cap))
    if k=='copy':return [min(cap,i.s) for i in te]
    if k in ['median','mean']:return [(st.median if k=='median' else st.fmean)(i.y for i in tr)]*len(te)
    if k.startswith('linear'):return linear(tr,te,k[6:],cap)
    raise ValueError(k)
methods=M+['median','mean','copy','linearT','linearS','linearTS','project']
def scores(v,y):
    delta=[a-b for a,b in zip(v,y)]
    p=[(v[i]-v[j])*(y[i]-y[j])for i,j in it.combinations(range(len(y)),2)]
    return [st.fmean(abs(x) for x in delta),max(map(abs,delta)),math.sqrt(st.fmean(x*x for x in delta)),st.fmean(delta),sum(x>1e-8 for x in p),sum(x< -1e-8 for x in p),sum(abs(x)<=1e-8 for x in p)]
def mae(v,y):return sum(abs(a-b) for a,b in zip(v,y))/len(y)
def hold(tr,te):
    y=[i.y for i in te]
    return {k:mae(pred(tr,te,k),y) for k in methods}
@lru_cache(None)
def upper_sets(n,order):
    return [m for m in range(1<<n) if all(not ((m>>i)&1) or (m>>j)&1 for i,j in order)]
def extremes(te,k,v):
    """Exact min/max MAE by nested upper sets on the union of all knots."""
    n=len(te);order=tuple((i,j) for i in range(n) for j in range(n) if i!=j and le(te[i],te[j],k))
    masks=upper_sets(n,order)
    knots=sorted({0.0,*[q.y for q in te],*[x for a in v for x in a]})
    assert math.isfinite(knots[-1])
    dp={(1<<n)-1:((0,()),(0,()))}
    for start,end in zip(knots,knots[1:]):
        need=sum(1<<i for i,(lo,hi) in enumerate(v) if lo>=end)
        allow=sum(1<<i for i,(lo,hi) in enumerate(v) if hi>=end)
        actual=sum(1<<i for i,x in enumerate(te) if x.y>=end)
        now={}
        for m in masks:
            if m&need!=need or m&allow!=m:continue
            linked=[r for s,r in dp.items() if m&s==m]
            if not linked:continue
            loss=(end-start)*(m^actual).bit_count()
            def step(which,op):
                best,seq=op(z[which] for z in linked)
                return best+loss,seq+(m,)
            now[m]=(step(0,min),step(1,max))
        dp=now
    ends=[op(s[j] for s in dp.values())for j,op in enumerate((min,max))]
    res=[]
    for loss,seq in ends:
        result=[sum((h-l) for l,h,m in zip(knots,knots[1:],seq) if (m>>i)&1) for i in range(n)]
        assert all(x-1e-8<=z<=y+1e-8 for (x,y),z in zip(v,result))
        assert all(result[i]<=result[j]+1e-8 for i,j in order)
        assert abs(mae(result,[q.y for q in te])-loss/n)<1e-7
        res.append((loss/n,result))
    return res
def rawmaze(tr,te,k):
    v=envelope(tr,te,k)
    return error(tr,k),error(tr+te,k),v,extremes(te,k,v)
