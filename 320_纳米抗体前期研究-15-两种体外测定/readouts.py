"""Intervals for observational tables only. Positive values, rational arithmetic."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,permutations
from math import sqrt,prod
import csv,json,sys
root=Path(__file__).resolve().parent
def rows(name):
    with (root/name).open(encoding='utf8') as f:return list(csv.DictReader(f))
def hull(text,mode='hull'):
    v=text.split('|')
    if mode=='first':v=v[:1]
    if mode=='last':v=v[-1:]
    bounds=[]
    for s in v:
        q=F(1,2*10**len(s.split('.')[1]))
        bounds.append((F(s)-q,F(s)+q))
    return min(a for a,b in bounds),max(b for a,b in bounds)
def mul(a,b):return (a[0]*b[0],a[1]*b[1])
def div(a,b):return (a[0]/b[1],a[1]/b[0])
def joint(bounds):
    z=list(bounds)
    return max(l for l,h in z),min(h for l,h in z)
def widen(a,s):return a[0]/s,a[1]*s
def point(v):return (F(v),F(v))
def ratio(d):return {i:div(h,r) for i,(h,r) in d.items()}
def critical(vals):
    a,b=joint(vals.values())
    return max(F(1),a/b)
def test(d):
    # s^2 is the largest simultaneous factor forced by a reversed pair.
    pairs={}
    for i,j in permutations(d,2):
        z=min(d[i][0][0]/d[j][0][1],d[j][1][0]/d[i][1][1])
        if z>1:pairs[i,j]=z
    c=max([F(1),*pairs.values()])
    # Validate a common order at the threshold without roots:
    # multiply all expanded intervals by s, giving [lo,hi*s^2].
    order=[];remaining=set(d);u=v=F(0)
    while remaining:
        candidates=[i for i in remaining if all(d[i][k][0]<=d[j][k][1]*c for j in remaining for k in (0,1))]
        assert candidates
        i=min(candidates);remaining.remove(i);u=max(u,d[i][0][0]);v=max(v,d[i][1][0])
        assert u<=d[i][0][1]*c and v<=d[i][1][1]*c
        order.append((i,u,v))
    f=critical(ratio(d))
    assert f>=1 and f>=c*c
    return dict(n=len(d),count=len(pairs),worst=[(i,j) for (i,j),p in pairs.items() if p==c],sq=c,
        extra=sqrt(float(c))-1,proportional=float(f)**.25-1,
        surviving=[sum(z>(1+F(p,100))**2 for z in pairs.values()) for p in [1,2,5,10,20]],
        scaled_order=order)
def panels(mode='hull'):
    a={}
    for r in rows('panels.csv'):
        name='.'.join(r[k] for k in ('table','block','time'))
        a.setdefault(name,{})[int(r['row'])]=tuple(hull(r[k],mode) for k in ('H','R'))
    return a
def figures(pad):
    out={}
    for a in rows('bars.csv'):
        z=F(a['zero']);u=F(a['px_per_unit'])*100
        v=[F(a['mark'+str(i)]) for i in range(1,5)]
        b=(z-max(v)-pad)/u,(z-min(v)+pad)/u
        assert b[0]>0
        out.setdefault(a['block'],{}).setdefault(int(a['row']),{})[a['end']]=b
    return {g:{i:(q['H'],q['R']) for i,q in x.items()} for g,x in out.items()}
def compare(t,f):
    # Ratio of relative functions Q=(H_after/H_initial)/(R_after/R_initial).
    rt,rf=ratio(t),ratio(f)
    k={i:div(rt[i],rf[i]) for i in t}
    levels={}
    for label,v in [('H',0),('R',1),('Q',2)]:
        def view(d):return ratio(d) if v==2 else {i:pair[v] for i,pair in d.items()}
        a,b=view(t),view(f)
        w={i:div(a[i],b[i]) for i in a}
        levels[label]=dict(table=a,chart=b,divide=w,common=joint(w.values()),
                 overlap=sum(l<=1<=h for l,h in w.values()),
                 opposite=[i for i in a if a[i][0]>1>b[i][1] or b[i][0]>1>a[i][1]],
                 max_over_min=critical(w))
    levels['deletions']={j:critical({i:y for i,y in k.items() if i!=j}) for j in k}
    return levels
def relative(block,mode='hull',time=8):
    p=panels(mode)
    initial=p['5.'+block+'.0']
    final=p['5.'+block+'.'+str(time)]
    return {i:tuple(div(b,a) for b,a in zip(final[i],initial[i])) for i in initial}
def cross(pad,mode='hull'):
    f=figures(pad)
    return {k:compare(relative(k,mode) if k!='C' else panels(mode)['9.C.-'],f[k])for k in f}
