"""Independent numerical check of counts using LP variables for each curve node.

Run python -B verify_sharp.py from this folder with scipy and openpyxl.
Only the original CFTR workbook is read. All test settings are transcribed
from the proposed finite certificates, not fitted here. This check is
numerical; the rational inequalities in the certificates remain decisive.
"""
import sys
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from statistics import fmean
import json
sys.path.insert(0,'../../.research-deps')
from openpyxl import load_workbook
from scipy.optimize import linprog

# End h, pivot d. h = 1/H.
GLOBAL=[(.35,.149),(.383,.1649),(.3835,.1651),(.3845,.1657),(.386,.1665),
        (.389,.1681),(.396,.1715),(.41,.1786),(.44,.1925),(.5,.22),(.7,.27),(1,.32)]
# End h, pivot d, non-right r.
T4=[(.05,.11,.4),(.08,.14,.4),(.11,.16,.75),(.16,.195,.75),(.23,.23,.75),
    (.4,.29,1),(1,.38,1)]
G3A=[(.10,.05,.75),(.20,.10,1),(.5,.25,1),(1,.35,1)]


def raw():
    wb=load_workbook(Path('source/41467_2019_10714_MOESM4_ESM.xlsx'),
                     read_only=True,data_only=True)
    table=list(wb['Figure1 a,b,c,d,e'].values)
    wb.close()
    out={}
    for i,h in enumerate(table):
        if not str(h[0]).startswith('['):
            continue
        name=h[0].split(']')[0][1:]
        curves={}
        for j in range(0,15,5):
            assert h[j]==h[0]
            block=table[i-1][j+1].removeprefix('Data')
            for side,n in [('B',j+1),('C',j+3)]:
                assert ('F508del' in h[n])==(side=='C') and h[n]==h[n+1]
                rows=[]
                for t in table[i+1:]:
                    if t[j] is None:
                        break
                    rows.append((F(str(t[j])),float(t[n]),float(t[n+1])))
                assert len(rows) in (9,10) and rows[0][0]==0
                assert all(u[0]<v[0] for u,v in zip(rows,rows[1:]))
                curves[block+side]=rows
        assert len(curves)==6
        out[name]=curves
    assert len(out)==6
    return out


def intervals(rows,pin,d):
    values=[v for x,*y in rows for v in y]
    width=d*(max(values)-min(values))
    base=fmean(rows[0][1:]) if pin else 0
    return [(x,min(a,b)-width-base,max(a,b)+width-base)
            for x,a,b in rows if x or not pin]


def solve(left,right,h,d,r,pin):
    """Minimize nonnegative common additive readout slack in left units.

    Variables are gain, offset, slack, g for all left and right points.
    Every pair in increasing x order is constrained directly. At h=0,
    gain=0 is allowed for a conservative infeasibility test only.
    r=None relaxes all 0<r<=1: drop cross-order constraints except
    left x <= right x and zero equality, which hold for every such r.
    """
    assert 0<=h<=1 and d>=0
    if r is not None:
        r=F(str(r))
        assert min(left[-1][0],right[-1][0]/r)>=2*max(left[1][0],right[1][0]/r)
    else:
        assert not pin
    a=intervals(left,pin,d)
    b=intervals(right,pin,d)
    nodes=a+b
    n=3+len(nodes)
    A=[];B=[]
    def leq(coeff,rhs=0):
        row=[0.]*n
        for j,z in coeff.items():
            row[j]=z
        A.append(row);B.append(rhs)

    for j,(x,l,u) in enumerate(nodes):
        J=j+3
        if j<len(a):
            leq({J:1,2:-1},u)
            leq({J:-1,2:-1},-l)
        else:
            leq({J:1,0:-u,1:-1,2:-1})
            leq({J:-1,0:l,1:1,2:-1})
        for k,(y,_,_) in enumerate(nodes):
            if j==k:
                continue
            on_left=j<len(a)
            other_left=k<len(a)
            if on_left==other_left:
                ordered=x<=y
            elif r is None:
                ordered=(x<=y if on_left else x==0)
            else:
                ordered=x*r<=y if on_left else x<=y*r
            if ordered:
                leq({J:1,k+3:-1})
    # Pinned: zero is fixed to 0 and all remaining nodes are nonnegative.
    bounds=[(h,1/h if h else None),(0,0) if pin else (None,None),(0,None)]
    bounds+=([(0,None)] if pin else [(None,None)])*len(nodes)
    ans=linprog([0,0,1]+[0]*len(nodes),A_ub=A,b_ub=B,bounds=bounds,
                method='highs-ds',options={'primal_feasibility_tolerance':1e-10,
                                           'dual_feasibility_tolerance':1e-10})
    assert ans.success,ans.message
    gap=float(ans.x[2])
    assert gap<1e-10 or gap>1e-8
    return {'feasible':gap<1e-10,'slack':gap,'gain':float(ans.x[0]),'offset':float(ans.x[1])}


def controls(data,h,d):
    out={}
    for name,curves in data.items():
        for s in 'BC':
            for i,j in combinations('123',2):
                key=name+'/'+i+s+':'+j+s
                a,b=curves[i+s],curves[j+s]
                result=solve(a,b,h,d,1,True)
                if h==0:
                    # Both orientations must work for a finite positive gain.
                    # With beta=0 allowed, one orientation alone may collapse
                    # an independently invalid curve to the constant zero.
                    rev=solve(b,a,h,d,1,True)
                    result['reverse_relaxation_slack']=rev['slack']
                    result['feasible']=result['feasible'] and rev['feasible']
                out[key]=result
    return out


def triple(curves,h,d,r,pin):
    return [solve(curves[i+'B'],curves[i+'C'],h,d,r,pin) for i in '123']


def slabs(data,settings,amo,count):
    lo=0
    out=[]
    for hi,d,r in settings:
        assert lo<hi<=1 and 0<r<=1
        control=controls(data,lo,d)
        excluded={k:v for k,v in control.items() if not v['feasible']}
        assert len(excluded)>=count,(lo,d,list(excluded))
        right=triple(data[amo],hi,d,r,False)
        assert all(a['feasible'] for a in right)
        print(amo,len(data),lo,hi,d,len(excluded))
        out.append(dict(h_lo=lo,h_hi=hi,d=d,r=r,left_impossible=excluded,right_witnesses=right))
        lo=hi
    assert lo==1
    return out


def attained(data,h,d,settings):
    control=controls(data,h,d)
    counts={name:sum(k.startswith(name+'/') and v['feasible'] for k,v in control.items())
            for name in data}
    print('retained',counts,'total',sum(counts.values()))
    print('not retained',[k for k,v in control.items() if not v['feasible']])
    comp={}
    for name,curves in data.items():
        r=settings.get(name,1)
        fixed=triple(curves,h,d,r,True)
        assert all(q['feasible'] for q in fixed)
        # Additional check with the less restrictive free baseline rule.
        free=triple(curves,h,d,r,False)
        assert all(q['feasible'] for q in free)
        report=dict(r=r,fixed=fixed,free=free)
        if r>1:
            nonright=triple(curves,h,d,None,False)
            assert any(not q['feasible'] for q in nonright)
            print(name,'slacks in relaxed non-right problem',[q['slack'] for q in nonright])
            report['relaxed_nonright']=nonright
        comp[name]=report
    return dict(h=h,d=d,retained=counts,controls=control,comparisons=comp)


def main():
    assert __debug__
    data=raw()
    output={}
    output['global']=slabs(data,[(h,d,1) for h,d in GLOBAL],'G3a',6)
    output['T4']=slabs({'T4':data['T4']},T4,'T4',2)
    output['G3a']=slabs({'G3a':data['G3a']},G3A,'G3a',1)
    solution=attained(data,.4,.17,{'T4':3000,'T8':450,'G3a':7})
    assert sum(solution['retained'].values())==30
    assert solution['retained']['T4']==4 and solution['retained']['G3a']==5
    output['solution']=solution
    t8=attained({'T8':data['T8']},.5,.3,{'T8':450})
    assert t8['retained']['T8']==6
    output['T8_separate']=t8
    Path('alternate_sharp.json').write_bytes((json.dumps(output,indent=1)+'\n').encode())


if __name__=='__main__':
    main()
