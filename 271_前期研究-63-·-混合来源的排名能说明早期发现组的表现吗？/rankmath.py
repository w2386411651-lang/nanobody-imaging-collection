"""Arithmetic on anonymous rank positions. All distances in half squared rank units."""
from fractions import Fraction as F
import csv
from pathlib import Path
from math import sqrt,comb,ceil
from itertools import permutations,combinations,product

def read(name):
    with open(name+'.csv',encoding='utf-8-sig',newline='') as fp:
        return list(csv.DictReader(fp))
def save(name,rows):
    with open(name+'.csv','w',encoding='utf8',newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        for r in rows:
            writer.writerow({k:f'{float(v):.10f}' if isinstance(v,(F,float))else v for k,v in r.items()})
def A(m):
    return F(m**3-m,12)
def ranks2(x):
    # Centered midranks multiplied by 2
    t=sorted(range(len(x)),key=x.__getitem__)
    out=[0]*len(x)
    a=0
    while a<len(x):
        b=a+1
        while b<len(x) and x[t[b]]==x[t[a]]:b+=1
        for i in t[a:b]:out[i]=a+b-len(x)
        a=b
    return out
def sums(x,y):
    u,v=ranks2(x),ranks2(y)
    return tuple(sum(a*b for a,b in zip(i,j))for i,j in ((u,u),(v,v),(u,v)))
def coeff(x,y):
    sx,sy,c=sums(x,y)
    return c/sqrt(sx*sy) if sx*sy else None
def synthetic(order):
    # X sorted position, Y order given by indices in increasing Y order.
    assert sorted(order)==list(range(1,len(order)+1))
    return 1-F(sum((a-b)**2 for a,b in enumerate(order,1)),2)/A(len(order))
inputs=read('source/counts')
labels={row['metric']:int(row['hundredths'])for row in inputs}
assert all([int(v[k])for k in ('total','library','clinical','flagged')]==[160,124,36,100]for v in inputs)
def limits(m,r):
    return ceil(F(199-2*r,200)*A(m)),int(F(201-2*r,200)*A(m))
def low(m,r,d):
    return max(-1,1-limits(m,r)[1]/A(d))
def worstfull(m,r,d):
    return -1+max(0,2*A(d)-limits(m,r)[1])/A(124)
