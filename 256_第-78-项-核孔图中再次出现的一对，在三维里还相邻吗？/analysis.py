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
from random import Random
from math import exp,floor,isfinite,inf
from hashlib import sha256
groups=range(1218);members=(87,90);gates=(5,10,20)
def quantile(vals,p):
    L=sorted(vals);x=(len(L)-1)*p;i=int(x)
    if i==len(L)-1:return L[i]
    return L[i]+(x-i)*(L[i+1]-L[i])
def data():
    XY={k:[{}for i in groups] for k in members};Z={};chan={}
    for r in read('source/coordinates'):
        k,i,g=[int(r[v])for v in ('member','row0','group_input')]
        XY[k][g][i]=complex(float(r['x_px']),float(r['y_px']))*130
        Z[k,i]=float(r['z_nm'])
        if k==87:chan[i]=int(r['round'])
    assert len(chan)==15315 and len(Z)==24681 and all(XY[k][i]for k in members for i in groups)
    return XY,Z,chan
def nn(X,Y,U=0j,within=False):
    out={}
    for p,x in X.items():
        ds=sorted((abs(x-y-U),q)for q,y in Y.items()if not within or p!=q)
        if ds and (len(ds)==1 or ds[0][0]<ds[1][0]):out[p]=ds[0]
    return out
def mutual(X,Y,U=0j,within=False):
    A=nn(X,Y,U,within);B=A if within else nn(Y,X,-U,within)
    return {(p,q):d for p,(d,q)in A.items()if q in B and B[q][1]==p and (not within or p<q)}
def candidates(X):return {e:d for e,d in mutual(X,X,within=True).items()if d<20}
def match(X,Y,A,B,t):
    L=mutual(X,Y,t);q={a:(u,d)for (a,u),d in L.items()}
    pairs={}
    for a,b in A:
        if a not in q or b not in q:continue
        u,c=q[a];v,d=q[b]
        if tuple(sorted((u,v)))in B:pairs[a,b,u,v]=max(c,d)
    return L,pairs
