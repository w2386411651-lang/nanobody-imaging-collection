"""Floating-point overlap audit for the two fixed model S constructions.
Run python -B alt_overlap.py next to the independent workbook reader alt.py.
No output files from the original analysis are used.
"""
from alt import *

def support(p,ctrl,r):
    cross=[t for e in CROSS for t in p.join(e,r)]
    assert all(overlapping(p.curves[a],p.curves[b],r) for a,b in CROSS)
    return p.base+[row for e in ctrl for row in p.control[e]]+cross

def endpoint(p,i):
    # index of B's first positive point, C's last point, and raw spans
    return (p.beg[i]+1,p.beg[i+4]-1,params(p.curves[i])[1],params(p.curves[i+3])[1])

def solve_model(p,ctrl,r,objective=None,require=None):
    M=support(p,ctrl,r)
    if require is not None:
        for i in range(3):
            l,u,db,dc=endpoint(p,i)
            # W>=require iff the rise dominates BOTH scale-weighted spans.
            M.append(p.row((l,1),(u,-1),(i,require*db)))
            M.append(p.row((l,1),(u,-1),(i+3,require*dc)))
    if objective:
        l,u,db,dc=endpoint(p,1)
        assert db>p.H*dc
        c=p.row((u,objective/db),(l,-objective/db))
    else:c=p.c
    # Connected-edge gain ratios imply every scale is at least H**(-5)
    # when s(2B)=1. Check connectivity directly.
    active={1}
    for _ in range(5):
        for i,j in tuple(ctrl)+CROSS:
            if i in active or j in active:active.update([i,j])
    assert len(active)==6
    bounds=[(p.H**(-5),p.H**5)]*6+[(0,None)]*(p.n-6)
    bounds[1]=(1,1)
    res=linprog(c,A_ub=np.vstack(M),b_ub=np.zeros(len(M)),bounds=bounds,method='highs-ds',
                options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
    assert res.status in (0,2),res.message
    if not res.success:return None
    v=res.x
    assert v[1]==1
    checked=p.validate(v/min(v[:6]),ctrl,r)
    W=[]
    for i in range(3):
        l,u,db,dc=endpoint(p,i)
        w=(v[u]-v[l])/max(db*v[i],dc*v[i+3])
        assert w>=-1.e-9 and (require is None or w>=require-1.e-9)
        W.append(float(w))
    return dict(r=str(r),controls=list(map(edge,ctrl)),W=W,scales_s2B_equal_one=list(v[:6]),
                z_values=list(v[6:]),fits=checked['fits'],max_error=checked['max_violation'])

def check(data,H,d):
    ctrl={};models={}
    for k,curves in data.items():
        p=Program(curves,H,d)
        # Screening by individual pinned r=1 compatibility is safe for S.
        # All remaining controls will be included at once.
        controls=[e for e in CAND if overlapping(curves[e[0]],curves[e[1]],F(1))
                  and p.solve([e],[],'test')is not None]
        ctrl[k]=controls;models[k]=p
    assert sum(map(len,ctrl.values()))==30
    p=models['T8']
    m=solve_model(p,ctrl['T8'],F(450),objective=1)
    M=solve_model(p,ctrl['T8'],F(450),objective=-1)
    db=params(p.curves[1])[1]
    blank,dc=params(p.curves[4])
    bound=H*(p.curves[4][-1][2]-blank+d*dc)/db
    # At r=450 in the first setting, monotonicity and the retained controls
    # imply s1B >= .18841/.20034 from 2B[3] <= 1B[3] (in z units).
    # 1B[8] <= 2B[9] = 3B[9] implies s3B >= .54066*s1B/.80266.
    # 2C[9] >= 1C[8] >= 3C[8] and 2B[1] <= 2C[5] give the last
    # difference using s3C >= s3B/H and s2C <= H*s1C <= H**2*s3C.
    floor=(.18841/.20034)*(.54066/.80266)*(.00358-.00025*H**2)/(H*db) if (H,d)==(2.5,.17) else 0
    assert abs(m['W'][1]-floor)<1e-9 and abs(M['W'][1]-bound)<1e-9
    lo=solve_model(p,ctrl['T8'],F(1100),objective=1)
    hi=solve_model(p,ctrl['T8'],F(1100),objective=-1)
    nine=solve_model(p,ctrl['T8'],F(1100),require=bound)
    print(H,'r=1100 T8 block 2',lo['W'][1],hi['W'][1],'all 3',nine['W'] if nine else None)
    assert abs(lo['W'][1])<1e-9 and abs(hi['W'][1]-bound)<1e-9 and nine
    report=dict(H=H,d=d,minimum=m,maximum=M,nominal_bound=bound,lower_bound_at_450=floor,
                alternate_r1100=dict(minimum=lo,maximum=hi,all_three_rises=nine))
    print(H,'T8 block 2',m['W'][1],M['W'][1],bound)
    keep={};common={}
    for k,p in models.items():
        r=F(REFERENCE.get(k,1))
        if k in REFERENCE:p.nonright()
        state=solve_model(p,ctrl[k],r)
        assert state is not None
        keep[k]=state
        if k not in REFERENCE:continue
        obj=solve_model(p,ctrl[k],r,require=bound)
        print(k,'at fixed r',obj['W'] if obj else None)
        assert obj is not None
        common[k]=obj
    report.update(unconstrained_witness=keep,all_three_rises=common)
    return report

def main():
    assert __debug__
    data=raw()
    out=[check(data,H,d)for H,d in [(2.5,.17),(2.2996,.188921)]]
    Path('alt_overlap.json').write_bytes((json.dumps(out,indent=1)+'\n').encode())
if __name__=='__main__':main()
