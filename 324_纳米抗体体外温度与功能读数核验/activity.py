"""Anonymous within-panel comparisons. Input units match the published table."""
from pathlib import Path
from math import sqrt
from itertools import combinations
import json,sys
root=Path(__file__).resolve().parent
table=json.loads((root/'inputs.json').read_bytes())['function']

def factor(rows,sign,scale=0,rounded=False):
    # scale times the displayed +/- and optional half-unit display rounding.
    # Work in half units. A horizontal interval cannot reverse a forced pair.
    x=[2*sign*t for t,h,e,z in rows]
    lo=[2*(h-scale*e)-int(rounded) for t,h,e,z in rows]
    hi=[2*(h+scale*e)+int(rounded) for t,h,e,z in rows]
    assert min(lo)>0
    pairs=[(i,j) for i in range(len(x)) for j in range(len(x)) if i!=j and x[i]+2*int(rounded)<=x[j]]
    ratio=max([1]+[lo[i]/hi[j] for i,j in pairs])
    # A separate feasibility check. At a given radius, the minimal feasible
    # fitted sequence is the maximum of all preceding lower end points.
    if not rounded:
        order=sorted(set(x)); m=0
        for t in order:
            m=max(m,max(lo[i] for i,z in enumerate(x) if z==t))
            assert m<=ratio*min(hi[i] for i,z in enumerate(x) if z==t)+1e-8
    return sqrt(ratio)

def panel(rows):
    H=[(a[0]-b[0])*(a[1]-b[1]) for a,b in combinations(rows,2)]
    r={'n':len(rows),'concordant':sum(t>0 for t in H),'opposed':sum(t<0 for t in H),'tied':H.count(0)}
    for s,key in [(1,'up'),(-1,'down')]:
        L=[[z for i,z in enumerate(rows) if i!=j] for j in range(len(rows))]
        r[key]=dict(centers=factor(rows,s),one_pm=factor(rows,s,1),rounding=factor(rows,s,0,True),
                    pm_and_rounding=factor(rows,s,1,True),two_pm_and_rounding=factor(rows,s,2,True),
                    best_single_omission=min(factor(a,s) for a in L),
                    best_omission_pm_rounding=min(factor(a,s,1,True) for a in L))
    return r

def check():
    # Independent finite search over the response intervals at the proposed
    # radius. Handles equal printed Tm. No biological observations are generated.
    for key in ['A','B']:
        a=table[key]
        for d in [1,-1]:
            for scale in [0,1,2]:
                f=factor(a,d,scale)
                def possible(t):
                    if t<1:return False
                    ends=[((h-e*scale)/t,(h+e*scale)*t) for _,h,e,_ in a]
                    for i,(x,*_) in enumerate(a):
                        for j,(y,*_) in enumerate(a):
                            if x*d<=y*d and ends[i][0]>ends[j][1]+1e-8:return False
                    return True
                assert possible(f+1e-7) and not possible(f-1e-7)
    assert abs(factor(table['A'],1)**2-2.16)<1e-10
    assert abs(factor(table['B'],1)**2-272/213)<1e-10
    assert abs(factor(table['A'],-1)**2-216/158)<1e-10
if __name__=='__main__':
    check()
    results={key:panel(table[key]) for key in ['A','B']}
    for ref in ['a','b']:
        results['A_source_'+ref]=panel([r for r in table['A'] if r[-1]==ref])
    path=root/'activity.json'
    if '--save' in sys.argv:path.write_text(json.dumps(results,indent=2)+'\n',encoding='utf8')
    else:assert results==json.loads(path.read_bytes())
    for k,r in results.items():
        print(k,r['concordant'],r['opposed'],r['tied'])
        for key in ['up','down']:print(key,*[round(v,5) for v in r[key].values()])
