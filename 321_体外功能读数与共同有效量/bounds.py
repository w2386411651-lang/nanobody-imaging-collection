"""Exact interval comparisons for tabular readouts. Standard library."""
from itertools import permutations
from fractions import Fraction as F
from math import prod
import csv
from pathlib import Path
root=Path(__file__).resolve().parent
def rows(name):
    with (root/name).open(encoding="utf8") as f:return list(csv.DictReader(f))
def ids(A):
    rows=sorted(set(i for i,j in A)); cols=sorted(set(j for i,j in A))
    assert len(rows)*len(cols)==len(A) and all(0<l<=u for l,u in A.values())
    return rows,cols
def cut(A,r=None,t=None):
    return {(i,j):v for (i,j),v in A.items() if (r is None or i in r) and (t is None or j in t)}
def box(v,pad):
    return F(v)-pad,F(v)+pad
def mul(a,b):
    return a[0]*b[0],a[1]*b[1]
def div(a,b):
    return a[0]/b[1],a[1]/b[0]
def cap(group,mode):
    data={}
    for r in rows("cap.csv"):
        m=int(r['month'])
        if r['block']!=group or not m: continue
        c=box(r['content'],F(1,20) if mode else 0)
        pad=(F(1,20) if group=='E' else F(1,2)) if mode==2 else 0
        p=(F(r['lower'])-pad,F(r['upper'])+pad) if mode else box(r['potency'],0)
        M={'P':p,'C':c,'CP':mul(c,p)}
        if r['sec_pct']:
            s=box(r['sec_pct'],F(1,20) if mode else 0)
            s=s[0]/100,s[1]/100
            M.update(M=s,CM=mul(c,s),PM=div(p,s))
        for k,v in M.items():data.setdefault(k,{})[r['table'],m]=v
    return data
def dual(w=1,rounding=True,version='us'):
    data={}
    for r in rows('dual.csv'):
        m=int(r['month'])
        if not m or (version=='drop' and m==1):continue
        if version=='ep' and r['table']=='22' and m==1:r['H']='2.132'
        def read(k,pad):
            return box(r[k],F(w)*F(r['pm_'+k])+(pad if rounding else 0))
        a,b=read('R',F(1,2000)),read('H',F(1,2000))
        c=read('content',F(1,20))
        s=box(r['sec_pct'],F(1,20) if rounding else 0)
        for k,v in dict(R=a,H=b,ratio=div(b,a),C=c,M=s).items():
            data.setdefault(k,{})[r['table'],m]=v
    return data
def constraints(A,model):
    # Every emitted rational q implies factor^power >= q.
    rows,cols=ids(A)
    if model in ('fixed','same'):
        for u in (rows if model=='fixed' else ['all']):
            B=cut(A,[u]) if model=='fixed' else A
            lo=max(B,key=lambda h:B[h][0]);hi=min(B,key=lambda h:B[h][1])
            yield B[lo][0]/B[hi][1],2,[(lo,hi)]
    elif model=='month':
        for j in cols:yield from constraints(cut(A,t=[j]),'same')
    elif model=='both':
        d={(k,i):max((A[i,j][0]/A[k,j][1],j) for j in cols) for k in rows for i in rows}
        for size in range(1,len(rows)+1):
            for r in permutations(rows,size):
                if r[0]!=min(r):continue
                edges=list(zip(r,r[1:]+r[:1]))
                yield prod(d[e][0] for e in edges),2*size,[((i,d[k,i][1]),(k,d[k,i][1])) for k,i in edges]
    else:raise ValueError(model)
def worst(A,model):
    best=F(1);n=1;w=[]
    for q,p,e in constraints(A,model):
        if q**n>best**p:best,n,w=q,p,e
    return best,n,w
def verify(A,model):
    rows,cols=ids(A)
    q,n,w=worst(A,model)
    s=float(q)**(1/n)
    x={i:1. for i in rows}
    if model=='both':
        for _ in range(len(rows)):
            for i in rows:
                x[i]=max(x[i],max(x[k]*float(A[i,j][0]/A[k,j][1])/s**2 for k in rows for j in cols))
    if model=='fixed':
        x={i:max(float(A[i,v][0])/s for v in cols) for i in rows}
    y={j:max(float(A[i,j][0])/x[i]/s for i in rows) for j in cols}
    if model=='same':y={j:max(y.values()) for j in cols}
    if model=='fixed':y={j:1. for j in cols}
    for (i,j),(l,h) in A.items():assert float(l)/s-1.e-8<=x[i]*y[j]<=float(h)*s+1.e-8
    return dict(factor=s,ratio=str(q),power=n,conflict=w,row=x,col=y)
def ok(A,model):return worst(A,model)[0]<=1
def min_width(fn):
    lo=F(0);hi=F(4)
    if fn(lo):return 0.
    assert fn(hi)
    for _ in range(33):
        m=(lo+hi)/2
        if fn(m):hi=m
        else:lo=m
    return float(hi)
