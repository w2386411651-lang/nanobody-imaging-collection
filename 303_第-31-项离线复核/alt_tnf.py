"""Independent numerical audit of Figure2g-j. Uses the printed nM axis as-is.
Only the three displayed observations of each block enter the LP, irrespective
of the displayed mean/SD. A shared response triplet is a numerical relation.
Run here with python -B alt_tnf.py, not with optimized Python.
"""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
from statistics import mean, stdev
import json
import sys
sys.path.insert(0, '../../.research-deps')
import numpy as np
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter as col
from scipy.optimize import linprog

BOOK = Path('source/42003_2026_10706_MOESM3_ESM.xlsx')
HASH = '8cfa67f4c8bf3e0b0e3e02b5fb5c18934d07329c5e80b7e3fab87692c15290de'
SHEET = 'Figure2g-j'
# inclusive row endpoints, 1-based nM column
LAYOUT = [('huNb1',8,15,6), ('huNb21',20,26,6), ('huNb1-huNb1',31,37,7),
          ('Adalimumab',43,50,7)]
TOL = 1.e-7

def check_summaries(ws):
    mismatch, data, baseline, total = [], {}, defaultdict(list), 0
    max_ok = [0.,0.]
    for name, first, last, k in LAYOUT:
        assert ws.cell(first-1,k).value=='nM'
        x = np.array([ws.cell(r,k).value for r in range(first,last+1)],float)
        assert x[0]==0 and min(x[1:])>0 and len(x)==len(set(x))
        assert max(x)>=2*min(x[1:])
        blocks=[]
        for b in range(3):
            j=k+1+6*b
            block=f'{name}-{b+1}'
            assert ws.cell(first-2,j).value==block
            assert ws.cell(first-1,j+3).value in ('MEAN','平均值')
            assert ws.cell(first-1,j+4).value in ('SD','标准差')
            rows=[]
            for row in range(first,last+1):
                values=[ws.cell(row,c).value for c in range(j,j+5)]
                assert all(type(z) in (int,float) and np.isfinite(z) for z in values)
                y=values[:3]
                reported=values[3:]
                actual=[mean(y),stdev(y)]
                diff=[abs(a-r) for a,r in zip(actual,reported)]
                total+=1
                if max(diff)>TOL:
                    match=[]
                    for ii,ll in combinations(range(3),2):
                        pair=[y[ii],y[ll]]
                        if abs(mean(pair)-reported[0])<=TOL and abs(stdev(pair)-reported[1])<=TOL:
                            match.append([col(j+c)+str(row) for c in (ii,ll)])
                    mismatch.append(dict(block=block,row=row,cells=f'{col(j)}{row}:{col(j+4)}{row}',
                                         three=y,reported_mean_sd=reported,
                                         calculated_mean_sd=actual,matching_two=match))
                else:
                    max_ok=[max(p,q) for p,q in zip(max_ok,diff)]
                rows.append(y)
            baseline[tuple(rows[0])].append(block)
            blocks.append(rows)
        data[name]=(first,x,np.array(blocks,float))
    assert total==90
    return data, dict(rows=total, tolerance_absolute=TOL, mismatch=mismatch,
                      matching=total-len(mismatch),max_matching_abs_error=max_ok,
                      zero_clusters=[dict(triplet=k,blocks=v)for k,v in baseline.items()])

def row_checks(data):
    comparisons = {}
    for name,(first,x,z) in data.items():
        for i,j in combinations(range(3),2):
            delta=z[j]-z[i]
            same=np.all(delta==0,axis=1)
            shifted=(np.ptp(delta,axis=1)<=TOL) & ~same
            same_unordered=np.all(np.sort(z[i],axis=1)==np.sort(z[j],axis=1),axis=1)
            def indices(cond):
                return [int(t)+first for t in np.flatnonzero(cond)]
            comparisons[name+'/'+str(i+1)+str(j+1)] = dict(
                equal=indices(same), equal_after_reordering_only=indices(same_unordered & ~same),
                add_constant_per_row={str(int(t)+first):float(np.mean(delta[t]))
                                       for t in np.flatnonzero(shifted)},
                single_offset_all_rows=bool(np.ptp(delta)<=TOL),
                single_offset_all_positive_rows=bool(np.ptp(delta[1:])<=TOL),
                other_rows=indices(~(same|shifted)))
    return comparisons

def common_k(x,z,H,d,h,ids):
    # t=(K/g)^h and v=(x/g)^h. At a positive x, Y=A*v/(v+t).
    # Positive amplitudes and t use one common margin in [0,1].
    Z=z[list(ids)]
    raw_spans=np.ptp(Z,axis=(1,2))
    scale=max(raw_spans)
    g=np.sqrt(min(x[1:])*max(x))
    assert min(raw_spans)>0 and g>0
    L=(Z[:,0,:].mean(axis=1)[:,None]-Z[:,1:,:].max(axis=2)-d*raw_spans[:,None])/scale
    U=(Z[:,0,:].mean(axis=1)[:,None]-Z[:,1:,:].min(axis=2)+d*raw_spans[:,None])/scale
    v=(x[1:]/g)**h
    basis=np.eye(len(ids)+2)
    amp,t,margin=basis[:-2],basis[-2],basis[-1]
    left,right=[],[]
    def bound(a,b):
        size=max(abs(a).max(),abs(b))
        left.append(a/size)
        right.append(b/size)
    for i,e in enumerate(amp):
        for l,u,f in zip(L[i],U[i],v):
            bound(l*t-f*e,-l*f)
            bound(f*e-u*t,u*f)
        bound(margin-e,0.)
    for i,j in permutations(range(len(ids)),2):
        bound(amp[i]-H*amp[j],0.)
    bound(margin-t,0.)
    result=linprog(-margin,left,right,bounds=[(0,None)]*(len(ids)+1)+[(0,1)],
                   method='highs-ds',options={'primal_feasibility_tolerance':1.e-10,
                                             'dual_feasibility_tolerance':1.e-10})
    assert result.status in (0,2),result.message
    if result.status==2:
        return dict(feasible=False,reason='infeasible')
    a=result.x[:-2]
    r,m=result.x[-2:]
    if m<=1.e-9:
        return dict(feasible=False,reason='numerically zero positive margin',margin=float(m))
    y=a[:,None]*v/(r+v)
    error=max(0.,float(np.max(L-y)),float(np.max(y-U)),float(max(a)-H*min(a)))
    assert min(a)>0 and r>0 and error<1.e-8
    return dict(feasible=True,margin=float(m),max_scaled_error=error,K_nM=float(g*r**(1/h)),
                amplitudes=[float(q*scale) for q in a])

def main():
    assert __debug__ and sha256(BOOK.read_bytes()).hexdigest()==HASH
    book=load_workbook(BOOK,data_only=True)
    ws=book[SHEET]
    data,summary=check_summaries(ws)
    compare=row_checks(data)
    tests=[]
    for name,(first,x,z) in data.items():
        for H,d in [(2.5,.17),(2.,.21)]:
            for h in (1,2):
                answers={}
                for ids in [*combinations(range(3),2),(0,1,2)]:
                    code=''.join(str(j+1) for j in ids)
                    answers[code]=common_k(x,z,H,d,h,ids)
                flags=[int(t['feasible']) for t in answers.values()]
                assert not flags[3] or all(flags[:3])
                tests.append(dict(name=name,H=H,d=d,h=h,solutions=answers))
                print(name,H,h,*flags)
    assert sum(len(t['solutions']) for t in tests)==64
    out=dict(workbook=BOOK.name,sha256=HASH,sheet=SHEET,summary=summary,within_group=compare,
             nM_row_order={k:x.tolist() for k,(_,x,_) in data.items()},
             notes=['common K, negative direction, printed nM, three displayed readings per row',
                    'matching row vectors use exact ordered equality as read by openpyxl',
                    'add_constant_per_row is second minus first with no column reordering',
                    'LP via SciPy HiGHS dual simplex. Numerical cross-check, not an exact certificate.'],
             tests=tests)
    Path('alt_tnf.json').write_bytes((json.dumps(out,indent=1,ensure_ascii=False,allow_nan=False)+'\n').encode())
    print('summary',summary['rows'],summary['matching'],len(summary['zero_clusters']))

if __name__=='__main__':
    main()
