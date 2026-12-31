"""Numerical checks on published aggregate counts. Standard library."""
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations,permutations
from statistics import fmean as avg
from math import fsum,sqrt
import csv
root=Path(__file__).resolve().parent
def read(name):
    with (root/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def fmt(x):return ('0' if abs(x)<1e-10 else format(x,'.12g')) if isinstance(x,float) else str(x)
def write(name,head,vals):
    with (root/(name+'.csv')).open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split())
        for r in vals:
            assert len(head.split())==len(r),r
            w.writerow(map(fmt,r))

from fractions import Fraction as F
from math import lcm,factorial,ceil
from itertools import product
def out(name,rows):
    z=list(rows)
    assert all(list(r)==list(z[0])for r in z)
    write(name,' '.join(z[0]),[r.values()for r in z])

from statistics import median
from math import radians,degrees,atan2,sin,cos,pi,comb,hypot
algs=['GA','G5M']
rings=['CR','NR']
D=45000000
def phase(a):
    z=[x*(2*pi/D) for x in a]
    return round(atan2(fsum(map(sin,z)),fsum(map(cos,z)))*D/(2*pi))%D
def sector(theta,phi):
    return ((theta-phi+D//2)//D)%8

def source():
    B={a:{} for a in algs}
    for r in read('source/centers'):
        B[r['method']][int(r['pore'])]=tuple(float(r[k])for k in ('x_nm','y_nm'))
    ids=defaultdict(list);data=defaultdict(list)
    for r in read('source/angles'):
        a=r['method'];i=int(r['pore']);q=int(r['source_row'])
        ids[a,q].append(i)
        for j in range(1,13):
            u=int(r['it'+str(j)])
            data[a,j,rings[u<0]].append((i,abs(u)-1))
    dup={a:{i for (b,k),L in ids.items() if len(L)>1 and b==a for i in L}for a in algs}
    return B,ids,dup,data
def count(n,V,c):
    t=[[0]*8 for _ in range(n+1)]
    for i,v in V:t[i][sector(v,c)]+=1
    return t
def freq(t,ignore=False):
    C=Counter(min(3,x)for row in t[1:]if not ignore or sum(row)for x in row)
    return tuple(C[k]for k in range(4))
