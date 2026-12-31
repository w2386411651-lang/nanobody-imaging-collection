"""Exact independent check of P and its free-correlation extension.
Run from the study directory. Standard library only. No witness is exported.

P requires x*z=y and (x*w)^2=v^2+(z*u)^2. The six parameters are
originally printed in scientific notation. Strict interior witnesses make
endpoint conventions immaterial for these data. A failed search is never
treated as a negative certificate.
"""
import csv
from collections import Counter
from pathlib import Path
from fractions import Fraction as Q

def parse(text):
    m,_,e=text.lower().partition("e")
    return Q(text), Q(10)**(int(e or "0")-len(m.partition(".")[2]))

def boxes(r,c):
    return tuple((d-c*h,d+c*h) for d,h in (parse(r[k])for k in 'XYZuvw'))


def witness(B,x,y,p,exact=False):
    # A rational point of the right triangle with legs q and z*p.
    # With positive rational t<1, both q and r decrease in t.
    (v,V),(w,W)=B[-2:]
    z=y/x
    left,right=Q(0),Q(1)
    for step in range(1,81):
        t=(left+right)/2
        q=z*p*(1-t*t)/(2*t)
        r=z*p*(1+t*t)/(2*t*x)
        if q<=v or r<=w:
            if q>=V or r>=W:return None
            right=t
        elif q>=V or r>=W:
            left=t
        else:
            cert=x,y,z,p,q,r
            assert all(l<value<h for (l,h),value in zip(B,cert))
            assert y==x*z and (x*r)**2==q*q+(z*p)**2
            return cert if exact else step
    return None


def search(B,exact=False):
    (a,A),(b,D),(c,C),(u,U),_,_=B
    lo=max(a,b/C)
    hi=min(A,D/c)
    attempts=0
    for level in range(1,8):
        for i in range(1,1<<level,2):
            x=lo+Q(i,1<<level)*(hi-lo)
            sy,ty=max(b,c*x),min(D,C*x)
            for j in range(1,1<<level,2):
                y=sy+Q(j,1<<level)*(ty-sy)
                for k in range(1,1<<level,2):
                    p=u+Q(k,1<<level)*(U-u)
                    attempts+=1
                    s=witness(B,x,y,p,exact)
                    if s:return s if exact else (level,attempts,s)
    raise ArithmeticError("Inconclusive: do not classify this record.")


def certify(B):
    (a,A),(b,D),(c,C),(u,U),(v,V),(w,W)=B
    assert min(a,b,c,u,v,w)>0
    if b>A*C or D<a*c:
        return (0,0,0),None
    # Construct a strict witness for the means alone.
    x=(max(a,b/C)+min(A,D/c))/2
    y=(max(b,c*x)+min(D,C*x))/2
    assert a<x<A and b<y<D and c<y/x<C
    # Triangle inequality excludes even a free correlation if x*w>v+z*u.
    if a*w>V+C*U:
        return (1,0,0),None
    # A direct P witness also proves free-correlation compatibility (rho=0).
    stats=search(B)
    return (1,1,1),stats


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O to enable exact checks.")
    table=list(csv.DictReader(Path('source/reported.csv').read_text(encoding='utf-8-sig').splitlines()))
    assert len(table)==32
    outcomes=[]
    for width in (Q(0),Q(1,2),Q(1)):
        answer=[certify(boxes(r,width)) for r in table]
        out=[flag for flag,_ in answer]
        stats=[s for _,s in answer if s]
        print('Width',width,'counts (means, P, free correlation)',*[sum(z) for z in zip(*out)])
        if stats:
            print('Positive cases by grid level',dict(Counter(s[0] for s in stats)),
                  'maximum dyadic depth',max(s[2] for s in stats))
        outcomes.append(out)
    assert outcomes[1]==outcomes[2]
    return outcomes


if __name__=='__main__':
    verify()
