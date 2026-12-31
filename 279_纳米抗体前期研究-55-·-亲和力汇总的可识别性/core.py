"""Rational compatibility tests for summaries. X*Z=Y; u,v,w in the same order."""
from fractions import Fraction as F
from decimal import Decimal
from itertools import product
from pathlib import Path
from math import isqrt
from collections import Counter
import csv
def inp(n):
    return list(csv.DictReader(Path(n+'.csv').read_text(encoding='utf-8-sig').splitlines()))
def put(n,labels,rows):
    with Path(n+'.csv').open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(labels.split());w.writerows(rows)
def parse(t):
    return F(t),F(10)**Decimal(t).as_tuple().exponent
def box(d,width):
    return tuple((v-width*s,v+width*s)for v,s in (parse(d[k])for k in 'XYZuvw'))
def prop(B):
    (a,A),(b,D),(c,C),(u,U),(v,V),(w,W)=B
    lo=max(c,b/A);hi=min(C,D/a)
    if lo>hi:return [0,0,0]
    qmin=(v*v+(lo*u)**2)/min(A,D/lo)**2
    qmax=(V*V+(hi*U)**2)/max(a,b/hi)**2
    # Variable correlation: minimize distance of [v,V] and z*[u,U] divided by max permitted x.
    # The minimum lies at a corner or segment boundary.
    opts=[lo,hi]+[k for k in [v/U,V/u,D/A]if lo<=k<=hi]
    cmin=min(max(0,v-z*U,z*u-V)/min(A,D/z)for z in opts)
    cmax=(V+hi*U)/max(a,b/hi)
    return [1,int(qmin<=W*W and qmax>=w*w),int(cmin<=W and cmax>=w)]
def absrange(a,b):
    return max(0,a,-b),max(abs(a),abs(b))
def gap(L,H,r):
    # [sqrt(L),sqrt(H)] enlarged by sqrt(r) below 0 or above 0
    return L>H+r and (L-H-r)**2>4*H*r
def realtest(B,n,sd=False):
    """One necessary screen. Includes covariance Cauchy bound and centered product norm."""
    (a,A),(b,D),(c,C),(u,U),(v,V),(w,W)=B
    t=F(n if sd else 1)
    if any(r*r*t<=e*e for r,e in [(A,u),(D,v),(C,w)]):return 'positive'
    j=n-1
    cl,ch=b-A*C,D-a*c
    if max(0,cl,-ch)*t>j*U*W:return 'covariance'
    if n==2:
        cases=[]
        for k in [1,-1]:
            x,y=(u*w/t,U*W/t)if k==1 else (-U*W/t,-u*w/t)
            if a*c+x>D or A*C+y<b:continue
            cases.append(k)
        if not cases:return 'two_mean'
        for k in cases:
            l,h=(c*u+a*w,C*U+A*W)if k==1 else absrange(c*u-A*W,C*U-a*w)
            if l<=V and h>=v:return 'open'
        return 'two_error'
    m=a*c;M=A*C
    cl=max(cl,-j*U*W/t);ch=min(ch,j*U*W/t)
    # T^2 multiplied by t, as are v^2 and the residual bound.
    Tlo=max(0,(a*w)**2+(c*u)**2+2*t*min(m*cl,M*cl)/j)
    Thi=(A*W)**2+(C*U)**2+2*t*max(m*ch,M*ch)/j
    R=F((n-2)*(n-1),2)*U*U*W*W/t + F((n-2)*(n-3),2*j*j)*max(cl*cl,ch*ch)*t
    if gap(Tlo,V*V,R)or gap(v*v,Thi,R):return 'residual'
    if n==3 and gap((u*w)**2/t,Thi,V*V):return 'residual'
    if cl>0 and V*V*j*M<t*b*b*cl:return 'holder'
    return 'open'
if __name__=='__main__':
    for row in inp('source/reported'):
        n=int(row['n'])
        bb=[box(row,k)for k in (F(0),F(1,2),F(1))]
        print(row['row'],n,*[''.join(map(str,prop(B)))for B in bb],*[realtest(B,n)for B in bb],realtest(bb[1],n,1))
