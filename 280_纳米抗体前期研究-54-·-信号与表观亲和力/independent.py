from pathlib import Path
from fractions import Fraction as Q
from csv import DictReader
from itertools import combinations,permutations
rows=[r for r in DictReader(Path('source/observations.csv').read_text(encoding='utf-8-sig').splitlines()) if r['series']=='I' and r['status']=='value']
X=[(Q(r['signal']),Q(r['s_signal'])) for r in rows]
Y=[(-Q(r['kd']),Q(r['kd_sd'])) for r in rows]
n=len(rows)
def prec(axis,t=1):
    return tuple(sum(1<<j for j,(b,v) in enumerate(axis) if i!=j and b+t*v<=a-t*u) for i,(a,u) in enumerate(axis))

assert n==11 and all(s>0 for _,s in X+Y)
labels=tuple(combinations(range(n),2))
def outcomes(P,mask=0,score=0):
    # Strict extension: all previous lower endpoints < current upper endpoint.
    # The bit labels store only pair directions; no ranks or labels are exported.
    if mask==(1<<n)-1:
        yield score
        return
    for i,m in enumerate(P):
        if m&~mask or mask>>i&1:continue
        bits=sum(1<<k for k,(a,b) in enumerate(labels) if a==i and mask>>b&1)
        yield from outcomes(P,mask|1<<i,score|bits)
def common(t):
    P=tuple(a|b for a,b in zip(prec(X,t),prec(Y,t)))
    mask=0
    for _ in range(n):
        z=next((i for i,m in enumerate(P) if not(m&~mask or mask>>i&1)),None)
        if z is None:return False
        mask|=1<<z
    return True
def gap(A,i,j):
    return (A[i][0]-A[j][0])/(A[i][1]+A[j][1])
def main():
    from collections import Counter
    u,v=(list(outcomes(prec(A)))for A in (X,Y))
    assert len(set(u))==len(u) and len(set(v))==len(v)
    hist=Counter((x^y).bit_count()for x in u for y in v)
    conflicts=[min(gap(X,i,j),gap(Y,j,i))for i,j in permutations(range(n),2)]
    aligned=[min(gap(X,i,j),gap(Y,i,j))for i,j in permutations(range(n),2)]
    infimum=max(conflicts)
    forced=sum(x>=1 for x in conflicts)
    possible=len(labels)-sum(x>=1 for x in aligned)
    print('n, comparisons, strict extension counts, joint configurations',n,len(labels),len(u),len(v),sum(hist.values()))
    print('Min/Max discordance',min(hist),max(hist),'pointwise bounds',forced,possible)
    print('Support (discordant comparisons, configuration count)',sorted(hist.items()))
    print('Strict common factor infimum',infimum,float(infimum))
    events=sorted({abs(gap(A,i,j)) for i,j in labels for A in (X,Y)}|{Q(0)})
    for a,b in zip(events,events[1:]+[events[-1]+1]):
        assert common(a)==(a>infimum)
        assert common((a+b)/2)==(a>=infimum)
    print('Validated all',len(events),'critical values and intervening open intervals')
if __name__=='__main__':main()

