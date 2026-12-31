"""Deterministic lower bounds on printed points in Long et al., Fig. 6C.
The search is heuristic. Its certificates are checked independently.
"""
from itertools import product
from math import isqrt
import numpy as np

def pixels(a, strict=False):
    r,g,b = a.astype(np.int16).transpose(2,0,1)
    eligible = ((r<=55)&(g<=67)&(b<=120)&(b-r>=45)&(b-g>=32)&(g>r))
    if strict:
        eligible = (r==37)&(g==49)&(b==95)
    y,x = np.nonzero(eligible[910:1352,128:758])
    return np.column_stack([x+128, y+910])

def intervals(p,r,e):
    x,y = p.T
    f = np.array([2+(x+u*r-a)*8/(b-a)
                  for u,a,b in product([-1,1],[123-e,123+e],[733-e,733+e])])
    t = np.array([(a-y+u*r)*60/(a-b)
                  for u,a,b in product([-1,1],[1354.5-e,1354.5+e],[899.5-e,899.5+e])])
    return f.min(0),f.max(0),np.maximum(0,t.min(0)),t.max(0)

def near(p,d):
    x,y=p.T
    a=np.zeros((int(y.max())+d+1,int(x.max())+d+2),np.int32)
    a[y,x+1]=1
    pre=a.cumsum(1,dtype=np.int32)
    n=np.zeros(len(p),np.int32)
    for j in range(-d,d+1):
        k=isqrt(d*d-j*j)
        n+=pre[y+j,x+k+1]-pre[y+j,x-k]
    return n

def greedy(p,d,order):
    w=np.ones((1380,800),bool)
    j,i=np.mgrid[-d:d+1,-d:d+1]
    keep = i*i+j*j>d*d
    out=[]
    for idx in order:
        x,y=p[idx]
        if w[y,x]:
            out.append(idx)
            w[y-d:y+d+1,x-d:x+d+1]&=keep
    return np.asarray(out)

def search(a,r=7,e=2,strict=False):
    p=pixels(a,strict)
    flo,fhi,tlo,thi=intervals(p,r,e)
    conditions={'any':np.ones(len(p),bool),'higher':tlo>fhi+1e-8,
                'double':tlo>2*fhi+1e-8,'lower':thi<flo-1e-8}
    result={}
    for name,ok in conditions.items():
        ids=np.flatnonzero(ok)
        if not len(ids):
            result[name]=[]
            continue
        data=p[ids]
        x,y=data.T
        n=near(data,2*r)
        perms=[np.lexsort((x,y)), np.lexsort((x,y,n))]
        for dx,dy in [(1,0),(0,1),(1,1),(-1,1),(1,2),(-1,2),(2,1),(-2,1)]:
            for z in [dx*x+dy*y, -dx*x-dy*y]:
                perms.extend([np.argsort(z,kind='stable'),np.lexsort((z,n))])
        sets=[ids[greedy(data,2*r,order)] for order in perms]
        winner=max(sets,key=lambda k:(len(k),tlo[k].sum()))
        result[name]=p[winner].tolist()
        if name=='any':
            for label,metric in [('sum',tlo),('excess',tlo-fhi)]:
                win=max(sets,key=lambda k:metric[k].sum())
                result[label]=p[win].tolist()
    return result
