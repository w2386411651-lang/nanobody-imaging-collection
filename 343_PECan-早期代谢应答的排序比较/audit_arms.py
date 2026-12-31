"""PECan independent verification by rank envelopes and integer-encoded polynomials.

No individual cross-figure pairing. Attribute marginal classes independently.
Only aggregate counts are printed. Run from the directory containing audit_plots.py.
"""
from collections import Counter
from itertools import permutations, combinations, product
from fractions import Fraction as Q
from functools import lru_cache
from math import prod, factorial
import contextlib,io
import numpy as np

# Re-run diagram-only checks and keep only aggregate quantities in stdout.
with contextlib.redirect_stdout(io.StringIO()):
    import audit_plots as p

def allowable(x,arm,criteria):
    patterns=Counter()
    for C in combinations(range(13),3):
        nr=np.array([j in C for j in range(13)])
        if arm[nr].sum()!=1:continue
        if not criteria(x[nr],x[~nr]):continue
        cols=np.r_[x[arm&nr],sorted(x[~arm&nr])]
        block=[[],[]]
        for j in np.where(~nr)[0]:
            row=tuple(2*int(x[j]>k+1e-8)+int(abs(x[j]-k)<1e-8) for k in cols)
            block[int(not arm[j])].append(row)
        patterns[tuple(tuple(sorted(g)) for g in block)]+=1
    return patterns

def verify_margins():
    # Figure 3b order and color inferred from vector curves. Do not use
    # continuous changes as labels. Validate primary group summaries.
    arms=np.array([round(q['non_stroking_color'][0],2)==.34 for q in p.pts])
    assert sum(arms)==5
    for r in (.005,.01,.04,.08):
        def valid(neg,pos):
            stats=[np.mean(neg),np.mean(pos),np.median(neg),np.median(pos),min(neg),max(neg)]
            return np.all(np.abs(np.array(stats)-[2.02,3.19,1.92,3.31,1.87,2.28])<=r)
        a=allowable(p.x,arms,valid)
        assert len(a)==1 and sum(a.values())==2
    # Re-extract each treatment color independently for the TPS scatter.
    chemo=p.scan(p.b,(660,144,1228,462),lambda r,g,b:(b>70)&(b-r>55)&(g-r>15),11,8,95)
    mono=p.scan(p.b,(660,144,1228,462),lambda r,g,b:(r>68)&(b>24)&(r-g>67)&(g<59),11,8,95)
    assert len(chemo)==8 and len(mono)==5
    tps=np.array([round((q-682)/5.21) for q,y,z in chemo+mono])
    arms=np.array([False]*len(chemo)+[True]*len(mono))
    def valid(neg,pos):
        return Counter(neg)==Counter(p.nr) and Counter(pos)==Counter(p.pr)
    b=allowable(tps,arms,valid)
    assert len(b)==1 and sum(b.values())==10
    aa,bb=next(iter(a)),next(iter(b))
    assert aa[0]==((2,2,2),)*4
    assert aa[1]==((0,0,0),(2,2,0),(2,2,1))+((2,2,2),)*3
    assert bb[0]==((0,2,2),)+((2,2,2),)*3
    assert bb[1]==((0,1,1),)*3+((0,2,2),)*2+((2,2,2),)
    print('Marginal assignments image, TPS',sum(a.values()),sum(b.values()),
          'distinct treatment score profiles',len(a),len(b))
    return aa,bb

def rank_blocks(rows):
    z=rows[0]+rows[1]
    blocks={
        'mono':(range(4),[0]), 'combination':(range(4,10),[1,2]),
        'mono_R_combo_NR':(range(4),[1,2]), 'combo_R_mono_NR':(range(4,10),[0]),
        'overall':(range(10),[0,1,2]),
        'omit_mono_NR':(range(10),[1,2]), 'omit_combo_low_NR':(range(10),[0,2]),
        'omit_combo_high_NR':(range(10),[0,1]),
    }
    nums={}
    for label,(rr,cc) in blocks.items():
        nums[label]=(sum(z[i][j] for i,j in product(rr,cc)),2*len(rr)*len(cc))
    for label,keys in [('within',('mono','combination')),('between',('mono_R_combo_NR','combo_R_mono_NR'))]:
        nums[label]=tuple(sum(nums[k][i] for k in keys) for i in (0,1))
    assert tuple(a+b for a,b in zip(nums['within'],nums['between']))==nums['overall']
    return {label:Q(*v) for label,v in nums.items()}

def couplings(a,b):
    # All 4! 6! 2! treatment- and outcome-preserving permutations.
    # Responders may then be sorted and nonresponders exchangeable in the
    # resampling distribution. Work only on their difference scores.
    possibilities=Counter()
    for col in [(0,1,2),(0,2,1)]:
        for ma,mc in product(permutations(b[0]),permutations(b[1])):
            rows=tuple(sorted(tuple(x[j]-y[col[j]] for j in range(3))
                         for x,y in zip(a[0]+a[1],ma+mc)))
            possibilities[rows]+=1
    assert sum(possibilities.values())==34560
    return possibilities

# The sampled difference in twice-U is a sum of ten iid row contributions
# conditional on the three nonresponder draws. Each contribution lies in
# [-6,6], so the probability numerator equals the sum of coefficients up to
# index 60 of (sum_i t**(contribution_i+6))**10. In base B > total mass every
# coefficient fits in one digit. A modulus B-1 sums retained coefficients.
BASE=10**11
DEN=3**3*10**10
@lru_cache(None)
def digits(h):
    assert len(h)==10 and min(h)>=-6 and max(h)<=6
    code=sum(BASE**(6+x) for x in h)**10
    assert code%(BASE-1)==10**10
    weak=(code%(BASE**61))%(BASE-1)
    tie=(code//BASE**60)%BASE
    return weak,tie

@lru_cache(None)
def independent(h):
    # Alternate exact check using grouped compositions and multinomial mass.
    values,multiplicities=zip(*Counter(h).items())
    def rec(j,k,mass,s):
        if j+1==len(values):
            r=s+k*values[j]
            w=mass*multiplicities[j]**k
            return w*(r<=0),w*(r==0),w
        q=[0,0,0]
        for t in range(k+1):
            choose=factorial(k)//factorial(t)//factorial(k-t)
            z=rec(j+1,k-t,mass*choose*multiplicities[j]**t,s+t*values[j])
            for i,v in enumerate(z):q[i]+=v
        return tuple(q)
    weak,tie,total=rec(0,10,1,0)
    assert total==10**10
    return weak,tie

def empirical(rows):
    weak=tie=0
    for draws in product(range(3),repeat=3):
        h=tuple(sorted(sum(row[i] for i in draws) for row in rows))
        w,t=digits(h)
        assert (w,t)==independent(h)
        weak+=w
        tie+=t
    return weak,tie

def main():
    a,b=verify_margins()
    t=rank_blocks(b)
    for u in range(3):
        x=tuple(tuple(tuple(u if j==1 else j for j in row) for row in block) for block in a)
        z=rank_blocks(x)
        print('Image unresolved order',u)
        for k in z:print(' ',k,'AUC image TPS difference',z[k],t[k],z[k]-t[k])
        dist=Counter()
        cases=couplings(x,b)
        for d,number in cases.items():
            assert Q(sum(map(sum,d)),60)==z['overall']-t['overall']
            dist[empirical(d)]+=number
        print('pair permutations, score matrices, distinct tails',
              sum(dist.values()),len(cases),len(dist))
        for k,measure in [('weak',lambda w,t:w),('strict',lambda w,t:w-t),('tied',lambda w,t:t)]:
            vals=[measure(*z) for z in dist]
            print(k,'numerator bounds',min(vals),max(vals),'denominator',DEN,
                  'probability bounds',min(vals)/DEN,max(vals)/DEN)
    print('Verified distinct conditional row polynomials',digits.cache_info().currsize)
    print('PASS. Conditional empirical resampling sensitivities only.')

if __name__=='__main__':
    if not __debug__:raise ValueError('Requires assertions')
    main()
