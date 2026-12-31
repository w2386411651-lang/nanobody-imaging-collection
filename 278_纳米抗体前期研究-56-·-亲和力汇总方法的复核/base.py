from fractions import Fraction as F
from decimal import Decimal
from pathlib import Path
import csv
from itertools import combinations, product
from math import isqrt
from collections import Counter
def inp(n):return list(csv.DictReader(Path(n+'.csv').read_text(encoding='utf-8-sig').splitlines()))
def put(n,labels,rows):
    with Path(n+'.csv').open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(labels.split());w.writerows(rows)
def parse(t):
    return F(t),F(10)**Decimal(t).as_tuple().exponent
def box(d,width):
    return tuple((v-width*s,v+width*s)for v,s in (parse(d[k])for k in 'XYZuvw'))
def root(q):
    scale=10**24
    assert q>=0
    m=isqrt(q.numerator*scale**2//q.denominator)
    return F(m,scale),F(m if m*m==q*scale**2 else m+1,scale)
def ambiguous():
    rr={(tab,d['row']):d for tab in ('reported','external')for d in inp('source/'+tab)}
    for x in inp('source/joint'):
        if x['status']in ('identical','distinct'):
            r=rr[x['table'],x['row']];n=int(r['n']);t=n if x['table']=='external' else 1
            yield x,r,n,t,F(x['width'])
