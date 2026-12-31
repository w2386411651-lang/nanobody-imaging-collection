"""Finite-rank bounds under an upper recording limit. Python standard library.

Input is aggregate information only. The geometric guarantee uses integer
assignment weights and an integer dynamic program. Numeric roots are used
only for illustrating the conditional t-test sensitivity and displayed bounds.
"""
import json
from math import acos, sqrt, pi

X_HIST = (2,5,20,30,46,42,22,4,4)
Y_LOW = (2,3,3,17,20,19,15,12,6,1)
TOP = 81
LAMBDA = 0.08
PENALTY = 0.16

def A(n):
    """Sum of squares of n consecutive ranks centered at their own mean."""
    return n*(n*n-1)/12

def p_t(n,r):
    """Two-sided Student approximation, t=r*sqrt((n-2)/(1-r^2)).
    Integrating (1-x*x)^((n-4)/2) by parts gives the recurrence below.
    """
    v = n-2
    q = 1-r*r
    if v%2:
        p, step, start = 2*acos(r)/pi, 2*r*sqrt(q)/pi, 1
    else:
        p, step, start = 1-r, r*q/2, 2
    for d in range(start,v,2):
        p -= step
        step *= q*(d+1)/(d+2)
    return p

def inv_t_p(n,p):
    lo,hi = 0.,.5
    for _ in range(55):
        m=(lo+hi)/2
        if p_t(n,m)>p: lo=m
        else: hi=m
    return (lo+hi)/2

def weights(n,k):
    # 100 times w=lambda*y+z, with y the observed centered Y ranks
    # and z the k centered ranks within its tied upper block (zero below it).
    # Minus z gives the same sorted list. Ties below the block average
    # permutations of these weights, so bounding the untied weights suffices.
    m=n-k
    return sorted([4*(2*i+1-n) for i in range(m)] +
                  [4*m+50*(2*j+1-k) for j in range(k)])

def score1200(n,k):
    """Upper bound on 1200*(X.w + .16*Lx), Lx=A(n)-sum(X^2).
    Sort X against w by rearrangement. A tie group over positions j,...,i-1
    has centered mean rank (i+j-n)/2 and incurs rank variance loss A(i-j).
    Maximize over every partition into groups of length <= max X bin size.
    """
    prefix=[0]
    for w in weights(n,k):
        prefix.append(prefix[-1]+w)
    dp=[0]
    for i in range(1,n+1):
        dp.append(max(dp[j] + 6*(i+j-n)*(prefix[i]-prefix[j])
                      +16*(i-j)*((i-j)**2-1)
                      for j in range(max(0,i-max(X_HIST)),i)))
    return dp[-1]

def row(n,k):
    V = A(n)
    Xmin = V-sum(map(A,X_HIST))
    Ymin = V-A(k)-sum(map(A,Y_LOW))
    Ynew = Ymin + A(k)
    B = score1200(n,k)/1200
    # Uniform lower bound on sqrt(X) by the secant on [Xmin,V].
    # C+Z=(1+lambda)*C - X.(lambda*y-z), where C=X.y and Z=X.z.
    # Also B-.16*Lx <= B*sqrt(X/V), for the upper bound.
    assert (1+LAMBDA)*.295*sqrt(Ymin)/(sqrt(V)+sqrt(Xmin)) < PENALTY
    assert B/(sqrt(V)*(sqrt(V)+sqrt(Xmin))) < PENALTY
    def lower(r,full=True):
        num=(1+LAMBDA)*r*sqrt(V*Ymin)-B
        return num/(V if num>0 else sqrt(Xmin*(Ynew if full else Ymin)))
    def upper(r,full=True):
        return ((1-LAMBDA)*r*(sqrt((V-A(k))/V) if full else 1)
                +B/sqrt(V*(Ynew if full else Ymin)))
    # Conditional on that p-value having been calculated by this exact
    # t approximation, rounded to two significant digits. The lower r
    # bounds used in the proof are deliberately rounded down.
    r_min={173:.2949,174:.2941,175:.2933}[n]
    r_max={173:.295,174:.2944,175:.2936}[n]
    assert p_t(n,r_min)>8.15e-5
    assert r_max>=.295 or p_t(n,r_max)<8.05e-5
    return dict(n=n,k=k,dual=B,full=[lower(.285),upper(.295)],
                partial=[lower(.285,False),upper(.295,False)],
                t_full=[lower(r_min),upper(r_max)],
                t_partial=[lower(r_min,False),upper(r_max,False)])

def example(with_p=False):
    # Synthetic counterexample using only rounded rho and the two histograms.
    # with_p additionally matches rounded t-based p. Neither case is
    # constrained by other study summaries or group annotations.
    n,k=174,81
    a=[i-(n-1)/2 for i in range(n)]
    y=a[:n-k]+[(n-k)/2]*k
    z=[u-b for u,b in zip(a,y)]
    scale=71430 if with_p else 67227
    order=sorted(range(n), key=lambda i:scale*y[i]+1000000*z[i])
    x=[a[order.index(i)] for i in range(n)]
    observed=sum(p*q for p,q in zip(x,y))
    delta=sum(p*q for p,q in zip(x,z))
    rho=observed/sqrt(A(n)*(A(n)-A(k)))
    assert .285<rho<.295
    if with_p:
        assert 8.05e-5<p_t(n,rho)<8.15e-5 and observed>delta
    else:
        assert observed<delta
    return dict(n=n,k=k,c=observed,z=delta,observed=rho,p_t=p_t(n,rho),
                lower=(observed-delta)/A(n),upper=(observed+delta)/A(n))

def compute():
    rows=[row(n,k) for n in range(173,176) for k in range(n-sum(Y_LOW),TOP+1)]
    aggregate={col:[min(r[col][0] for r in rows), max(r[col][1] for r in rows)]
               for col in ('full','partial','t_full','t_partial')}
    return dict(bounds=aggregate,example=example(),example_t=example(True),cases=rows,
                t_p_compatible_rho={n:[max(.285,inv_t_p(n,8.15e-5)),
                                       min(.295,inv_t_p(n,8.05e-5))]
                                    for n in (173,174,175)})

if __name__=='__main__':
    print(json.dumps(compute(),indent=2))
