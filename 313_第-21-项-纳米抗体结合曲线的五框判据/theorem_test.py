"""Exact, deterministic tests of interval_theorem.md. Standard library only.
Run: python -B theorem_test.py  (without -O). All data are mathematical examples.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
from random import Random
from collections import Counter
if not __debug__:
    raise RuntimeError('Run without -O, so that all checks execute.')

def anchor(B):
    return any(u < l2 and U < L2
               for l,u,L,U in B for l2,u2,L2,U2 in B)

def ordered(B):
    return all(not ((u<l2 and L>=U2) or (u==l2 and L>U2))
               for l,u,L,U in B for l2,u2,L2,U2 in B)

def rising(B,h,rebuild):
    if not ordered(B):
        return False
    if max(L for l,u,L,U in B) > min(U for l,u,L,U in B):
        return fixed(B,h,rebuild)
    # Weak common overlap in y, including a single shared value.
    # With c=1 an arbitrarily small positive d works. Use a geometric
    # sequence of exact fractions and recheck, independent of triplets.
    d=F(1)
    ends=[(F(l**h,1+l**h),F(u**h,1+u**h),L,U)for l,u,L,U in B]
    for _ in range(100):
        a=max(L-d*v for w,v,L,U in ends)
        if all(a+d*w<=U and a+d*v>=L for w,v,L,U in ends):
            return True
        d/=2
    raise ArithmeticError('small-amplitude witness not located')

def fixed(B, h, reconstruct=False):
    """Independent integer Fourier-Motzkin elimination in a,b; c is last.
    h is an integer or a positive Fraction with all x exact denominator powers.
    """
    def xpow(x):
        if isinstance(h, int):
            return x**h
        r=0
        while r**h.denominator < x:
            r+=1
        assert r**h.denominator==x
        return r**h.numerator
    # a + p*b + q*c <= r (upper), >= r (lower).
    upper=set()
    lower=set()
    for l,u,L,U in B:
        lt=xpow(l)
        ut=xpow(u)
        upper.add((lt,-U*lt,U))
        lower.add((ut,-L*ut,L))
    # Eliminate a by comparing all lower and upper bounds.
    plus=set()
    minus=set()
    solo=set()
    for p,q,r in upper:
        for P,Q,R in lower:
            # (p-P)*b + (q-Q)*c <= r-R
            if p==P:
                solo.add((q-Q,r-R))
            elif p>P:
                plus.add((p-P,q-Q,r-R))
            else:
                minus.add((p-P,q-Q,r-R))
    # Eliminate b. The constraints sent to accept() have form z*c <= t.
    # Retain exact numerators/positive denominators for all finite endpoints.
    lo,ld=0,1
    hi,hd=1,0
    def accept(z,t):
        nonlocal lo,ld,hi,hd
        if z==0:
            return t>=0
        if z>0:
            if t<=0:
                return False  # c must be strictly positive
            if t*hd < hi*z:
                hi,hd=t,z
        elif -t*ld > lo*(-z):
            lo,ld=-t,-z
        return lo*hd <= hi*ld
    for z,t in solo:
        if not accept(z,t):
            return False
    for p,q,r in plus:
        for P,Q,R in minus:
            if not accept(p*Q-P*q,p*R-P*r):
                return False
    if reconstruct:
        c=F(hi,hd) if hd else F(lo,ld)+1
        assert c>0
        limits=[(r-q*c)/p for p,q,r in plus]
        b=min(limits) if limits else max((r-q*c)/p for p,q,r in minus)
        a=max(r-p*b-q*c for p,q,r in lower)
        assert b>a*c
        for l,u,L,U in B:
            lt=xpow(l)
            ut=xpow(u)
            assert (a+b*lt)/(1+c*lt)<=U and (a+b*ut)/(1+c*ut)>=L
    return True

def rule(B,h):
    """Cross-multiplied endpoint criteria. Return type and a short reason."""
    lines=sorted([(l**h,U,'U',i) for i,(l,u,L,U) in enumerate(B)] +
                 [(u**h,L,'L',i) for i,(l,u,L,U) in enumerate(B)])
    for x,y,s,i in lines:
        if s!='L':
            continue
        for z,w,t,j in lines:
            if t=='U' and ((x==z and y>w) or (x<z and y>=w)):
                return 'ordered', {i,j}
    for (x,y,s,i),(z,w,t,j),(v,r,p,k) in combinations(lines,3):
        if s==t or s!=p or not(x<z<v and y<w<r):
            continue
        # q(0) < q(c) < q(infinity) for 0<c<infinity, even for x=0.
        if s=='U' and (w-y)*(v-x)*z >= (r-y)*(z-x)*v:
            return 'infinite', {i,j,k}
        if s=='L' and (w-y)*(v-x) <= (r-y)*(z-x):
            return 'zero', {i,j,k}
    for (x,y,s,i),(z,w,t,j),(v,r,p,k),(a,b,q,m) in combinations(lines,4):
        if s==t or s!=p or t!=q or not(x<z<v<a and y<w<r<b):
            continue
        delta=(z-x)*(a-v)*(r-y)*(b-w)-(w-y)*(b-r)*(v-x)*(a-z)
        if (s=='U' and delta<0) or (s=='L' and delta>0):
            return s+t+p+q,{i,j,k,m}
    return 'ok',set()

def points(xs,ys):
    return [(x,x,y,y) for x,y in zip(xs,ys,strict=True)]

totals=Counter()
details=Counter()
reasons=Counter()
def audit(B,H,label,expected=None,rebuild=True):
    anchored=anchor(B)
    assert all(0<=l<=u and L<=U for l,u,L,U in B)
    flags=[]
    for h in H:
        direct=(fixed if anchored else rising)(B,h,rebuild)
        reason,who=rule(B,h)
        assert direct==(reason=='ok'), (h,B,reason,direct)
        if not direct:
            assert 1<=len(who)<=4
            W=[B[i] for i in who]
            # The witness may lack an anchor. Ordered failures then follow
            # directly from strict monotonicity, not from an unanchored LP.
            if reason!='ordered' or anchor(W):
                assert not fixed(W,h), (B,W,h,reason)
        reasons[reason]+=1
        flags.append('1' if direct else '0')
    trace=''.join(flags)
    assert '0' not in trace.strip('0'), (H,B,trace)
    if expected is not None:
        assert trace==expected,(B,trace,expected)
    totals[label]+=1
    details[label]+=len(H)
    return trace

def run():
    H=range(1,6)
    examples=[
        ('c=0 only at h=1',points([0,1,2],[0,1,2]),'01111'),
        ('c infinite at h=1',points([1,2,4],[0,2,3]),'01111'),
        ('coincident and translated',points([0,0,1,2],[-5,-5,-4,-3]),'01111'),
        ('coincident conflict',points([0,0,1],[-5,-4,-3]),'00000'),
        ('flat pair',points([0,1,2],[0,0,1]),'00000'),
        ('one anchor',points([0,1],[0,1]),'11111'),
        ('closed singleton',points([0,1,2,3],[0,30,48,54]),'01000'),
        ('half-open (1,2]',points([0,1,2],[0,11,22])+[(3,3,27,33)],'01000'),
        ('cross-ratio alone insufficient',points([0,1,2,3],[0,1,2,3]),'00000'),
        ('repeated x, positive width',[(0,0,-4,0),(0,1,0,1),(0,1,2,3),(2,3,4,6)],'11111'),
    ]
    for name,B,e in examples:
        print(name,audit(B,H,'directed',e),flush=True)
    for m in range(1,25):
        D=64+3**12
        B=points([0,1,64],[0,D,64*D])+[(729,729,65*3**12,729*D)]
        assert fixed(B,F(m,6),True)==(6<m<=12)
    # Without the order assumption the halfspaces alone allow a constant.
    assert fixed(points([0,1],[2,2]),1) and not anchor(points([0,1],[2,2]))
    # Exhaust all distinct boxes with corners on the 3 by 3 grid.
    intervals=[(a,b)for a in range(3)for b in range(a,3)]
    grid=[(l,u,L-1,U-1)for (l,u),(L,U) in product(intervals,repeat=2)]
    for k in [2,3,4]:
        for B in combinations(grid,k):
            if anchor(B):
                audit(B,[1,2,3],'grid',rebuild=False)
            elif k<=3:
                audit(B,[1,2,3],'no_anchor_grid')
    # All strictly rising four-point examples from two larger grids.
    for xs in combinations(range(6),4):
        for ys in combinations(range(-2,7),4):
            audit(points(xs,ys),H,'four_exact')
    # Exact positive instances at rational h. Multiplying y by a common
    # denominator leaves integer coordinates; m maps to h=m/6 on x=t^6.
    rng=Random(7817)
    for _ in range(120):
        xs=sorted(rng.sample(range(8),4))
        m=rng.randrange(1,8)
        d=rng.randrange(1,11)
        base=rng.randrange(-20,21)
        den=lcm(*(d+x**m for x in xs))
        ys=[(base*den)+(den//(d+x**m))*x**m for x in xs]
        B=points(xs,ys)
        audit(B,range(1,8),'planted','0'*(m-1)+'1'+'0'*(7-m))
        for j in range(1,8):
            assert fixed(points([x**6 for x in xs],ys),F(j,6),True)==(m==j)
    # Positive-width boxes and incompatible variants, including near ties.
    for _ in range(900):
        B=[]
        for x in rng.sample(range(9),rng.randint(4,7)):
            y=240*x//(3+x)
            y+=rng.randint(-9,9)
            B.append((x,x+rng.randint(0,1),y-rng.randint(0,14),y+rng.randint(0,14)))
        if anchor(B):
            audit(B,H,'mixed')
    for _ in range(300):
        # All x intervals share x=2. No strict anchor, yet there may
        # be disjoint y intervals that force positive amplitude.
        B=[]
        for j in range(rng.randint(2,6)):
            l,u=rng.randint(0,2),rng.randint(2,5)
            y=rng.randint(-5,5)
            B.append((l,u,y,y+rng.randint(0,3)))
        assert not anchor(B)
        audit(B,H,'no_anchor_mixed')
    assert all(reasons[s] for s in ['ordered','zero','infinite','ULUL','LULU','ok'])
    print('families',dict(totals),'total',sum(totals.values()))
    print('comparisons',dict(details),'total',sum(details.values()))
    print('reasons',dict(reasons))
    print('additional exact rational-power checks',120*7+24)
    print('PASS')

if __name__=='__main__':
    run()
