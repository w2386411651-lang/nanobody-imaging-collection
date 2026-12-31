"""Exact compatibility of geometric centres with arithmetic SEMs for n=2.

Let X,Y,Z be positive geometric means and let u,v,w be the raw-scale
sample SDs divided by sqrt(2), all in the stated order. A pair with
geometric mean X and SEM u has arithmetic mean sqrt(X^2+u^2), hence
entries sqrt(X^2+u^2) +/- u in either order. Both are positive. Multiplying
corresponding x and z gives Y=XZ. Up to a simultaneous permutation, the
only two relative alignments produce

    S = u sqrt(Z^2+w^2) + w sqrt(X^2+u^2), or
   |D|,  D = u sqrt(Z^2+w^2) - w sqrt(X^2+u^2)

for v. These relations are sufficient as well as necessary by construction.

The allowed rectangle for X,Z intersects a product band. Its logarithm
is convex and therefore connected, as is its product with the intervals
for u,w. Each continuous signed expression takes every value between its
minimum and maximum. A crossing of the target interval thus proves existence.

D increases with Z,u and decreases with X,w. In particular its derivative
in u is sqrt(Z^2+w^2) - wu/sqrt(X^2+u^2)>0, and the analogous inequality
holds with the opposite sign for w. The smallest feasible X and largest
feasible Z occur together; likewise the largest X and smallest Z.
Testing D against [v_low,v_high] and its negative accounts for |D|.

S increases in all four inputs. A minimum uses both lower errors and the
smallest allowed product, a maximum the upper errors and largest product.
To see why, decrease or increase X and Z together toward the corresponding
rectangle corner, stopping at the appropriate product limit. On a fixed
product m, S/(uw) = sqrt(1+(X/u)^2)+sqrt(1+(Z/w)^2) is strictly convex
in log X and symmetric around X/u=Z/w. A maximum occurs at an endpoint.
The minimum is at X^2=m*u/w if allowed, otherwise at the nearer endpoint.
At the interior minimum S^2 = 4*(u^2*w^2+m*u*w).

No floating point roots are used. All endpoints are exact decimal
fractions; all radical comparisons square only after checking signs.
"""
import csv
from fractions import Fraction as Q
from pathlib import Path


def _interval(t,width):
    mantissa,_,exp=t.lower().partition('e')
    half=width*Q(10)**(int(exp or '0')-len(mantissa.partition('.')[2]))
    return Q(t)-half,Q(t)+half


def _sign(x):
    return int(x>0)-int(x<0)


def _radicals(X,Z,u,w):
    return u*u*(Z*Z+w*w),w*w*(X*X+u*u)


def _sum(A,B,q):
    """Compare sqrt(A)+sqrt(B) with q, for A,B,q>0."""
    t=q*q-A-B
    return 1 if t<=0 else _sign(4*A*B-t*t)


def _diff(A,B,q):
    """Compare sqrt(A)-sqrt(B) with q, for A,B>0 and any rational q."""
    if q<0:return -_diff(B,A,-q)
    t=A-B-q*q
    if q==0:return _sign(t)
    return -1 if t<=0 else _sign(t*t-4*q*q*B)


def _tests(box):
    (a,A),(b,B),(c,C),(u,U),(v,V),(w,W)=box
    assert all(x>0 and x<=y for x,y in box)
    low,high=max(a*c,b),min(A*C,B)
    if low>high:return False,False
    minD=_radicals(min(A,B/c),max(c,b/A),u,W)
    maxD=_radicals(max(a,b/C),min(C,B/a),U,w)
    opposite=any(_diff(*minD,r)<=0 and _diff(*maxD,l)>=0
                 for l,r in ((v,V),(-V,-v)))
    l,r=max(a,low/C),min(A,low/c)
    turn=low*u/w
    if l*l<=turn<=r*r:
        min_ok=4*(u*u*w*w+low*u*w)<=V*V
    else:
        x=l if turn<l*l else r
        min_ok=_sum(*_radicals(x,low/x,u,w),V)<=0
    max_ok=any(_sum(*_radicals(x,high/x,U,W),v)>=0
               for x in (max(a,high/C),min(A,high/c)))
    return min_ok and max_ok,opposite


def _middle(box):
    # Rational interior point in polygon coordinates (X,Y,u,w).
    (a,A),(b,B),(c,C),(u,U),_,(w,W)=box
    x=(max(a,b/C)+min(A,B/c))/2
    y=(max(b,c*x)+min(B,C*x))/2
    return x,y,(u+U)/2,(w+W)/2


def _linear(P,Q1,r):
    return tuple(p+(q-p)*r for p,q in zip(P,Q1))


def _interior(box):
    # The feasible polygon in (X,Y), cut by cX<=Y<=CX, is convex.
    # Locate an interior point by bisection on an extremal segment,
    # mixing slightly toward a strict interior point if necessary.
    (a,A),(b,B),(c,C),(u,U),(v,V),(w,W)=box
    xmin,xmax=max(a,b/C),min(A,B/c)
    start=(xmax,xmax*max(c,b/A),u,W)
    stop =(xmin,xmin*min(C,B/a),U,w)
    mid=_middle(box)
    for l,h in ((v,V),(-V,-v)):
        P,Q1=start,stop
        for _ in range(72):
            T=_linear(P,Q1,Q(1,2))
            x,y,p,q=T
            AB=_radicals(x,y/x,p,q)
            if _diff(*AB,l)<=0:P=T
            elif _diff(*AB,h)>=0:Q1=T
            else:
                for j in range(1,65):
                    x,y,p,q=_linear(T,mid,Q(1,1<<j))
                    AB=_radicals(x,y/x,p,q)
                    if _diff(*AB,l)>0 and _diff(*AB,h)<0:
                        return x,y/x,p,q
                break
    raise ArithmeticError('No strict interior point found')


def _factor(center,error,k):
    # Approximate the positive root r>1 of center*(r-1/r)/2=error.
    l,h=Q(1),1+2*error/center
    for _ in range(k):
        t=(l+h)/2
        if center*(t-1/t)<2*error:l=t
        else:h=t
    return (l+h)/2


def _witness(box):
    # Rational geometric parameterization with exactly prescribed centres.
    # Independently test both products and raw differences. No root rounding.
    x,z,p,q=_interior(box)
    for depth in (8,16,32,64,128,256):
        s,t=_factor(x,p,depth),_factor(z,q,depth)
        X=(x*s,x/s)
        Z=(z/t,z*t)
        Y=tuple(i*j for i,j in zip(X,Z))
        if all(left>0 and right>0 and
               low*low<left*right<high*high and
               2*l<abs(left-right)<2*h
               for (left,right),(low,high),(l,h) in zip((X,Y,Z),box[:3],box[3:])):
            return True
    raise ArithmeticError('Strict rational witness check failed')


def run():
    """Map (row as integer, width as string) to 'yes' or 'no'."""
    if not __debug__:
        raise RuntimeError('Run without -O to enable all exact checks')
    with Path('source/reported.csv').open(encoding='utf-8-sig',newline='') as f:
        data=[r for r in csv.DictReader(f) if int(r['n'])==2]
    assert len(data)==len({int(r['row']) for r in data})==12
    results={}
    for width in (Q(1,2),Q(1)):
        for row in data:
            box=tuple(_interval(row[k],width) for k in 'XYZuvw')
            same,opposite=_tests(box)
            # This data set admits no same-direction solutions. For every
            # allowed opposite pair verify an actual rational construction.
            assert not same
            if opposite:
                assert _witness(box)
            key=(int(row['row']),str(width))
            results[key]='yes' if same or opposite else 'no'
    assert all(results[i,'1']=='yes' for (i,d),s in results.items()
               if d=='1/2' and s=='yes')
    return results


if __name__=='__main__':
    result=run()
    for d in ('1/2','1'):
        print('Width',d,'of one final decimal place')
        for answer in ('yes','no','unknown'):
            matches=sorted(i for (i,k),state in result.items() if k==d and state==answer)
            print(answer,len(matches),'rows',matches)
    print('All positive cases verified with strictly interior rational pairs.')
