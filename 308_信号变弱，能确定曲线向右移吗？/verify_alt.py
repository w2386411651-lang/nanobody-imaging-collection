"""Independent check by three-block joint floating-point linear programs.

Run from this directory: python -B verify_alt.py (requires SciPy).
For each curve subtract its minimum and divide by its observed span.
A pair of new positive vertical scales a,b with a+b=1 and a free
intercept k gives B -> a*B, C -> b*C + k.  The original-scale slope
is b*span_B/(a*span_C).  All cross-order comparisons cost d because
the two half-widths sum to d; within-curve conditions have a separate
constant lower bound.  Both comparisons apply at exact ties.

The first LP includes the boundary a*b=0 only to find the infimum.
A second maximizes the smallest of the six scales at that infimum,
to check attainment. All orderings use exact rational input levels;
LP coefficients and results are floating point (HiGHS). This is a
cross-check of numerical thresholds, not a proof near a boundary.
"""
from fractions import Fraction as Q
from pathlib import Path
import json
import sys

sys.path.insert(0, '../../.research-deps')
from scipy.optimize import linprog
from read_cftr import load

EPS=1e-9
TARGETS=(0,1,2,5,10)
# Variables (a,b,k) for each block, d, z (minimum scale).
EQ=[[int(j in (i,i+1)) for j in range(11)] for i in (0,3,6)]
POS=[]
for i in (0,1,3,4,6,7):
    row=[0]*11
    row[i],row[-1]=-1,1
    POS.append(row)

def curve(rows):
    data=[(Q(x),*sorted(map(Q,ys))) for x,_,ys in rows]
    m=min(lo for x,lo,hi in data)
    span=max(hi for x,lo,hi in data)-m
    return [(x,(lo-m)/span,(hi-m)/span) for x,lo,hi in data]

def prep(data,group):
    ratios=set()
    comparisons=[]
    floor=Q(0)
    for i in range(3):
        B,C=[curve(data[f'{group}_{i+1}_{name}']) for name in 'BC']
        assert [p[0] for p in B]==[p[0] for p in C]
        for one in (B,C):
            floor=max(floor,max((lo-hi)/2 for x,lo,_ in one for y,_,hi in one if x<=y))
        for x,lx,hx in B:
            for y,ly,hy in C:
                if x*y:
                    ratios.add(y/x)
                bc=[0]*11
                cb=[0]*11
                bc[3*i:3*i+3]=[float(lx),-float(hy),-1]
                cb[3*i:3*i+3]=[-float(hx),float(ly),1]
                bc[9]=cb[9]=-1
                comparisons.append((x,y,bc,cb))
    return sorted(ratios),comparisons,float(floor)

def optimize(r,comparisons,floor):
    # This LP couples all three blocks and includes every pair, no thinning.
    A=POS.copy()
    for x,y,bc,cb in comparisons:
        v=x*r
        if v<=y:
            A.append(bc)
        if v>=y:
            A.append(cb)
    def solve(for_margin,d):
        ans=linprog([0]*9+([0,-1] if for_margin else [1,0]), A_ub=A,
                    b_ub=[0]*len(A), A_eq=EQ, b_eq=[1,1,1],
                    bounds=[(0,1),(0,1),(None,None)]*3+[(floor,d),(0,.5)],
                    method='highs-ds', options={'primal_feasibility_tolerance':1e-10,
                    'dual_feasibility_tolerance':1e-10})
        assert ans.success,ans.message
        return ans.x
    d=float(solve(False,None)[9])
    d=max(d,floor)
    margin=float(solve(True,d)[10])
    return d,margin

def cells(ratios):
    start=Q(0)
    for q in ratios:
        yield (start+q)/2
        yield q
        start=q
    yield start+1

def ranges(mask,ratios):
    out=[]
    for i,yes in enumerate(mask):
        if yes and (i==0 or not mask[i-1]):
            left='(0' if i==0 else ('[' if i%2 else '(')+str(ratios[(i-1)//2])
        if yes and (i+1==len(mask) or not mask[i+1]):
            right='inf)' if i+1==len(mask) else str(ratios[i//2])+(']' if i%2 else ')')
            out.append(left+','+right)
    return out

def check(data,group):
    qs,comp,floor=prep(data,group)
    points=list(cells(qs))
    results=[optimize(r,comp,floor) for r in points]
    best=min(d for d,m in results)
    fixed,margin=results[points.index(1)]
    def accepted(d):
        return [v<d-EPS or (abs(v-d)<=EPS and m>EPS) for v,m in results]
    tests={str(p):ranges(accepted(p/100),qs) for p in TARGETS}
    ans={'floor':floor,'best':best,'best_attained':any(accepted(best)),
         'one':fixed,'one_attained':margin>EPS,'r_at_best':ranges(accepted(best),qs),
         'ranges_pct':tests,'breaks':list(map(str,qs)),
         'infimum':[d for d,m in results],'positive_at_infimum':[m>EPS for d,m in results]}
    print(group,len(points),best,ans['best_attained'],fixed,ans['one_attained'],tests['5'],flush=True)
    return ans

if __name__=='__main__':
    assert __debug__
    data,_=load()
    groups=sorted({k.rsplit('_',2)[0] for k in data if k.startswith(('A_','S_'))})
    assert len(groups)==9
    result={group:check(data,group) for group in groups}
    Path('alt.json').write_bytes((json.dumps(result,indent=1)+'\n').encode())
