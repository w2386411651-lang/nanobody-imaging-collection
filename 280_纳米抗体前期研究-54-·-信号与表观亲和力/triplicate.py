"""Finite-sample rank bounds for two triplicates. Standard library only.

No distributional model. Each group comprises exactly three real numbers.
All inputs can be exact decimal strings or fractions. Sample SD uses divisor 2.
Strict wins exclude ties. The two endpoints may come from different triples.
"""
from fractions import Fraction as Q
from functools import lru_cache

def rational(t):
    return t if isinstance(t, Q) else Q(str(t))

def sign(a):
    return (a > 0) - (a < 0)

def binomial(a, b, rad):
    """Sign of a + b*sqrt(rad), using rational operations."""
    if not rad or not b:
        return sign(a)
    if not a or sign(a) == sign(b):
        return sign(b)
    return sign(a) * sign(a*a - b*b*rad)

def compare(delta, a, p, b=0, q=0):
    """Compare sqrt(3)*delta with a*sqrt(p) + b*sqrt(q)."""
    x = sign(delta)
    y = binomial(a*p, b, p*q) if p else sign(b) * sign(q)
    if x != y:
        return sign(x-y)
    if not x:
        return 0
    return x * binomial(3*delta*delta - a*a*p - b*b*q, -2*a*b, p*q)

def _relations(delta, u, v):
    # u is the larger sample variance. Order of output is q=1,...,9.
    def test(i, j):
        return compare(delta, i, u, j, v)
    r = 4*u - 3*v
    return (test(2,2), test(2,1), min(test(2,-1),test(1,1)), test(1,1),
            min(test(-1,2),compare(2*delta,1,r,-1,v)), test(1,-1),
            test(-1,1), compare(2*delta,-1,r,-1,v), test(-1,-1))

@lru_cache(maxsize=24000)
def _from_moments(d, u, v):
    if v < 0 or u < v:
        raise ValueError('Need nonnegative variances in decreasing order')
    x = _relations(d, u, v)
    y = _relations(-d, u, v)
    assert list(x)==sorted(x) and list(y)==sorted(y)
    return x.count(1), y.count(-1)

def from_variances(mean_a, var_a, mean_b, var_b):
    """Sharp min and max strict wins A > B, out of nine cross-comparisons."""
    d = rational(mean_a)-rational(mean_b)
    u,v = sorted((rational(var_a),rational(var_b)), reverse=True)
    return _from_moments(d,u,v)

def bounds(mean_a, sd_a, mean_b, sd_b):
    """Use sample SDs and means, not standard errors."""
    a,b = rational(sd_a),rational(sd_b)
    if min(a,b) < 0:
        raise ValueError('Negative SD')
    return from_variances(mean_a,a*a,mean_b,b*b)

def paired_bounds(mean_a, sd_a, mean_b, sd_b):
    """Sharp min and max strict wins out of three with arbitrary matching."""
    a,b = rational(sd_a),rational(sd_b)
    if min(a,b) < 0:
        raise ValueError('Negative SD')
    d = rational(mean_a)-rational(mean_b)
    u,v = max(a,b)**2,min(a,b)**2
    # At least one draw wins in every pairing iff d exceeds -(M-m)/sqrt(3)
    # (dominance in the opposite direction is then impossible).
    def count(t, relation):
        s = _relations(t,u,v)
        return sum(s[i]==relation for i in (6,3,0))
    # Three nonwins possible when d <= -(M-m)/sqrt(3), two when d <= (M+m)/sqrt(3).
    return count(d,1), count(-d,-1)

def comparisons(values_a,values_b):
    a,b = list(map(rational,values_a)),list(map(rational,values_b))
    if len(a)!=3 or len(b)!=3:
        raise ValueError('Need three observations per group')
    return sum(x>y for x in a for y in b)

def moments(values):
    v = list(map(rational,values))
    if len(v)!=3:
        raise ValueError('Expected three values')
    avg = sum(v)/3
    return avg,sum((t-avg)**2 for t in v)/2
