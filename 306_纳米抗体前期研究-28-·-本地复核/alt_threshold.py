"""Retrospective finite-cell audit for T8 block 2 under model S.
Run from this directory with python -B alt_threshold.py. Uses alt.py and
alt_overlap.py and the published workbook only. Index 0 is the blank.
All r comparisons use the exact workbook XML decimals. LP feasibility and
objective values are numerical. Two necessary bounds use exact decimals.
"""
from alt_overlap import *
from decimal import Decimal, localcontext

def pretty(r):
    with localcontext() as ctx:
        ctx.prec=32
        return str(Decimal(r.numerator)/Decimal(r.denominator))

def raw_y():
    with ZipFile(SOURCE) as archive:
        tab=ElementTree.fromstring(archive.read('xl/worksheets/sheet1.xml'))
        values={c.get('r'):c.findtext('{*}v') for c in tab.findall('.//{*}c')}
    return [[sorted(F(values[c+str(i)]) for c in pair) for i in range(57,67)]
            for pair in ['BC','GH','LM','DE','IJ','NO']]

def necessary(x,H,d):
    y=raw_y()
    H=F(str(H));d=F(str(d))
    blank=[sum(q[0])/2 for q in y]
    span=[max(v[1] for v in q)-min(v[0] for v in q) for q in y]
    L=lambda i,k:y[i][k][0]-blank[i]-d*span[i]
    U=lambda i,k:y[i][k][1]-blank[i]+d*span[i]
    assert span[1]>H*span[4]
    # For r <= x2C[9]/x2B[3], z2B[3] <= z2C[9], impossible:
    # z2B[3] >= L(1,3) > H*U(4,9) >= s2C*U(4,9) >= z2C[9].
    assert L(1,3)>H*U(4,9)>0
    a=x[4][9][0]/x[1][3][0]
    # For r <= x2C[5]/x2B[1], z2B[1] <= z2C[5].
    # Retained controls also require z3C[8] <= z1C[8] <= z2C[9],
    # s2C <= H*s1C <= H^2*s3C and s3C >= s3B/H.
    assert x[5][8][0]<=x[3][8][0]<=x[4][9][0]
    b=x[4][5][0]/x[1][1][0]
    delta=L(5,8)-H*H*U(4,5)
    # The bound s3B >= L(1,3)*L(0,8)/(U(0,3)*U(2,9)) follows
    # from z2B[3] <= z1B[3] and z1B[8] <= z2B[9] = z3B[9].
    assert x[1][3][0]<=x[0][3][0] and x[0][8][0]<=x[1][9][0]==x[2][9][0]
    assert min(U(4,5),U(0,3),U(2,9),L(1,3),L(0,8))>0
    # Also z2B[5] = z3B[5] gives an independent bound.
    assert x[1][5][0]==x[2][5][0] and U(2,5)>0
    scale=max(L(1,3)*L(0,8)/(U(0,3)*U(2,9)),L(1,5)/U(2,5))
    floor=max(F(0),scale*delta/(H*span[1]))
    # At exactly e, z2C[9]=z2B[2]=z3B[2]=z3C[9]. Since z2B[1]<=z2C[7],
    # the rise is at least s3C*(L(5,9)-H^2*U(4,7)). This argument needs
    # both directions of the coincident-node inequalities at e.
    e=x[4][9][0]/x[1][2][0]
    assert e==x[5][9][0]/x[2][2][0] and x[1][2][0]==x[2][2][0]
    assert x[1][1][0]*e<x[4][7][0] and U(4,7)>0
    isolated=scale*(L(5,9)-H**2*U(4,7))/(H*span[1])
    assert isolated>0 and a<b<e
    return a,b,floor,e,isolated,dict(infeasible_through=str(a),positive_if_delta_positive_through=str(b),
        gap_at_or_below_a=str(L(1,3)-H*U(4,9)),delta=str(delta),s3B_lower=str(scale),
        isolated_nonflat_tie=str(e),isolated_decimal=pretty(e),
        isolated_lower_bound=str(isolated),isolated_lower_decimal=pretty(isolated),
        W_floor_through_b=str(floor),W_floor_decimal=pretty(floor))

def sweep(x,H,d):
    p=Program(x,H,d)
    ctrl=[e for e in CAND if overlapping(x[e[0]],x[e[1]],F(1))
          and p.solve([e],[],'screen')is not None]
    assert ctrl==[(0,1),(0,2),(1,2),(3,4),(3,5)]
    hi=min(x[j][-1][0]/(2*x[i][1][0]) for i,j in CROSS)
    assert all(x[i][1][0]==x[j][1][0] and x[i][-1][0]==x[j][-1][0] for i,j in CROSS)
    ties={F(1):[],hi:[]}
    for i,j in CROSS:
        for k,(u,*_) in enumerate(x[i][1:],1):
            for m,(v,*_) in enumerate(x[j][1:],1):
                r=v/u
                if 1<r<=hi:
                    ties.setdefault(r,[]).append(f'{labels[j]}[{m}]/{labels[i]}[{k}]')
    a,b,floor,e,isolated,bounds=necessary(x,H,d)
    cuts=sorted(ties)
    assert a in cuts and b in cuts and e in cuts
    first=None
    log=[]
    errors=[]
    def test(r):
        v=solve_model(p,ctrl,r,objective=1)
        assert (v is None)==(r<=a)
        if v is None:
            return 'infeasible',None,None
        w=v['W'][1]
        errors.append(v['max_error'])
        target=isolated if r==e else floor if r<=b else 0
        assert abs(w-float(target))<1e-9
        return ('flat' if abs(w)<1e-9 else 'positive'),w,v
    # Between two consecutive crossings, every row of this LP is constant.
    # At each right endpoint, re-solve imposing equality at every tie.
    for left,right in zip(cuts,cuts[1:]):
        mid=(left+right)/2
        state,w,v=test(mid)
        tie,wt,t=test(right)
        log.append(dict(left=str(left),right=str(right),right_crossings=ties[right],
                        open_interval=state,minimum=w,at_right=tie,minimum_at_right=wt))
        if first is None and state=='flat':
            first=dict(left=str(left),right=str(right),left_decimal=pretty(left),right_decimal=pretty(right),
                       lower_crossings=ties[left],upper_crossings=ties[right],witness=v)
    assert first and F(first['left'])==(b if floor>0 else a)
    count=Counter((u['open_interval'],u['at_right']) for u in log)
    print(H,d,'first cell',first['left_decimal'],first['right_decimal'],count,flush=True)
    print(first['lower_crossings'],first['upper_crossings'],flush=True)
    print('W floor',float(floor),'max error',max(errors),flush=True)
    return dict(H=H,d=d,controls=list(map(edge,ctrl)),normalization='s2B=1',
                isolated_tie_witness=test(e)[2],
                first_flat_open_cell=first,necessary_bounds=bounds,
                max_checked_constraint_error=max(errors),overlap_upper_inclusive=str(hi),
                open_cells=len(log),right_endpoints=len(log),sweep=log)

def main():
    assert __debug__
    x=raw()['T8']
    out=[sweep(x,H,d)for H,d in ((2.5,.17),(2.2996,.188921))]
    Path('alt_threshold.json').write_bytes((json.dumps(out,indent=1)+'\n').encode())
if __name__=='__main__':main()

