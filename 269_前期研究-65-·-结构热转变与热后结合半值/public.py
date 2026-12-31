"""Published aggregate signals only. Python standard library."""
from pathlib import Path
import csv,math,itertools
from functools import lru_cache
from typing import NamedTuple
ROOT=Path(__file__).resolve().parent
inf=math.inf
def read(name):
    with (ROOT/(name+".csv")).open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
def fmt(x):
    return format(x,'.11g') if isinstance(x,float) else str(x)
def save(name,fields,rows):
    with (ROOT/(name+'.csv')).open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(fields.split())
        for r in rows:
            assert len(r)==len(fields.split()),r
            w.writerow(map(fmt,r))
meta={r["id"]:r for r in read("source/summary")}
points=read("source/points")
class Record(NamedTuple):
    i:str
    s:str
    a:float
    b:float
    l:float
    u:float
    branches:str
    rebound:int
    shapes:int
    gaps:int
@lru_cache(None)
def grid(i,p=50,delta=0,first=False,wide=False,trim=0,last=False,common=False):
    """Enumerate admissible above/below patterns. Single denominator per series."""
    q=[r for r in points if r['id']==i and r['note']!='omitted' and not(i.startswith("J") and int(r["temp"])==trim)]
    if common:
        assert i[0] in 'JCY'
        if i[0]=='C':baseline=q[0]
        q=[r for r in q if int(r["temp"]) in (50,60,70)]
        assert len(q)==3
    t=[int(r['temp']) for r in q]
    tag='wide_' if wide else ''
    v=[(float(r[tag+'lo']),float(r[tag+'hi'])) for r in q]
    norm=meta[i]['ref']=='first' or first and i[0] in 'JHF'
    bl,bh=v[0] if norm else (100,100)
    if common and norm:
        bl,bh=float(baseline[tag+'lo']),float(baseline[tag+'hi'])
        norm=False
    paths=[((1,) if norm else (),bl,inf)]
    for l,u in v[int(norm):]:
        new=[]
        for seq,low,top in paths:
            need=max(low,100*l/(p+delta))
            if need<=bh+1e-10 and need<top-1e-10:new.append((seq+(0,),need,top))
            limit=min(top,100*u/(p-delta))
            if low<limit-1e-10:new.append((seq+(1,),low,limit))
        paths=new
    spans=set();rebound=0
    for seq,_,_ in paths:
        hits=[j for j,z in enumerate(seq) if not z and (j==0 or seq[j-1])]
        rebound+=int(bool(hits) and any(seq[hits[0]+1:]))
        if hits:
            j=hits[-1] if last else hits[0]
            spans.add((t[j-1] if j else -inf,t[j]))
        else:spans.add((t[-1],inf))
    s=sorted(spans)
    return s[0][0],s[-1][1],"|".join(f'{a}..{b}' for a,b in s),rebound,len(paths),sum(a[1]<b[0] for a,b in zip(s,s[1:]))
def dataset(ids='JCH',extra=0,**kw):
    out=[]
    for i,r in meta.items():
        if i[0] not in ids:continue
        x=float(r['tm']); h=.5*10**(-len(r['tm'].partition('.')[2]))+extra
        out.append(Record(i,r['paper'],round(x-h,7),round(x+h,7),*grid(i,**kw)))
    return out
def pairs(r):
    return [(i,j,i.l-j.u) for i,j in itertools.permutations(r,2) if i.b<=j.a and math.isfinite(i.l-j.u)]
def bias(r):
    low=max(i.l-i.b for i in r);high=min(i.u-i.a for i in r)
    err=max(0,(low-high)/2)
    return err,low-err,high+err
def parts(r):
    return sorted(set(a.s for a in r))
def split(r):
    return [[a for a in r if a.s==s] for s in parts(r)]
def stats(r):
    m=max([0]+[w/2 for _,_,w in pairs(r)])
    p=max([0]+[w/2 for i,j,w in pairs(r) if i.s==j.s])
    e=max(0,max(i.l-i.b for i in r),max(i.a-i.u for i in r))
    c=max(0,(max(i.l for i in r)-min(i.u for i in r))/2)
    return [len(r),len(parts(r)),e,bias(r)[0],c,m,max(bias(g)[0] for g in split(r)),p]
cols='n papers direct additive constant monotone separate_add separate_mono'
def paths(r):
    """Strongest inequality per study pair, then all simple paths and cycles."""
    edges={}
    for i,j,w in pairs(r):
        k=i.s,j.s
        if k not in edges or w>edges[k][0]:edges[k]=(w,i.i+'>'+j.i)
    nodes=parts(r);out=[]
    for size in range(1,len(nodes)+1):
        for path in itertools.permutations(nodes,size):
            for loop in [False,True]:
                if (size==1 and not loop) or (loop and path[0]!=min(path)):continue
                t=path+(path[:1] if loop else ())
                steps=list(zip(t,t[1:]))
                if all(k in edges for k in steps):
                    out.append((int(not loop),len(steps),sum(edges[k][0] for k in steps),"".join(t)," ".join(edges[k][1] for k in steps)))
    return out
def bound(Q,d):
    return max([0]+[(w-(d if open_ else 0))/(2*n) for open_,n,w,_,_ in Q])
def spread(Q,e):
    if any(not r and w>2*k*e+1e-9 for r,k,w,_,_ in Q):return inf
    return max([0]+[w-2*k*e for r,k,w,_,_ in Q if r])
def witness(r,e):
    # p_s is minus the shift applied to the fitted value.
    p={s:0.0 for s in parts(r)}
    for _ in range(len(p)):
        for i,j,w in pairs(r):
            p[j.s]=max(p[j.s],p[i.s]+w-2*e)
    for j in r:
        f=max([-1000,j.l-e+p[j.s]]+[i.l-e+p[i.s] for i in r if i.b<=j.a])
        y=f-p[j.s]
        z=min(max(y,j.l),j.u)
        assert abs(y-z)<=e+1e-8
        yield [j.i,-p[j.s],f,y,z,abs(y-z)]
