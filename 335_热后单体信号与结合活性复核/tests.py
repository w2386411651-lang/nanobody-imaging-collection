"""Independent mathematical checks and numerical regression tests."""
import argparse,json
from itertools import product,combinations_with_replacement,combinations
from pathlib import Path
import math
from calibration import affine,compatible
from measure import images,traces,features
import numpy as np

def corners(boxes):
    # Geometric oracle. At an extremal feasible nonnegative slope a
    # transversal is horizontal or goes through two rectangle corners.
    if max(y[0] for x,y in boxes)<=min(y[1] for x,y in boxes):return True
    xy=set(p for x,y in boxes for p in product(x,y))
    for (a,b),(c,d) in combinations(xy,2):
        m,n=d-b,c-a
        if n==0 or m*n<0:continue
        if n<0:n,m=-n,-m
        k=b*n-a*m
        if all(m*x[0]+k<=n*y[1] and m*x[1]+k>=n*y[0] for x,y in boxes):
            return True
    return False

def test_math():
    n=0
    intervals=list(combinations_with_replacement((0,1,2),2))
    for boxes in combinations_with_replacement(product(intervals,intervals),3):
        assert (affine(boxes) is not None)==corners(boxes)
        n+=1
    assert n==8436
    for x,y in [(.3,.6),(.25,.5),(.6,.9)]:
        # Two observationally identical latent compositions, even if
        # monomer area is calibrated and dose response is additive.
        assert math.isclose(x,1*x+0*(y-x)) and math.isclose(x,y*(x/y))
    print('PASS',n,'geometric calibration problems and identifiability controls')

def test_data(q):
    b,g,t,s=[q[k] for k in ('binding4','monomer4','bars10','shape10')]
    assert b['ordinal']==7 and b['n']==9 and b['log_axis_offset_px']<3
    assert .294<b['center']<.298
    c=g['central']
    assert .593<c['height']<.597 and .661<c['window_area']<.664
    assert (c['reference_width_px'],c['second_width_px'])==(32,33)
    for v in g['ranges'].values():assert v['scenarios']==120
    h=g['ranges']['4']
    assert .182<h['height_excess_min']<.184 and .024<h['window_excess_min']<.026
    assert 0<h['gap_all_height']<.02 and h['gap_all_area']<0
    assert g['ranges']['8']['window_excess_min']<0
    for key in ('height','window_area'):
        prev=[c[key],c[key]]
        for k in ('centers','0','2','4','8'):
            l,u=g['ranges'][k][key]
            assert l<=prev[0]<=prev[1]<=u
            prev=[l,u]
    for j,row in enumerate(t['center']):
        assert abs(row['thermal']-[.412,.180,.022][j])<.001
        assert abs(row['binding']-[.635,.417,.127][j])<.001
        assert abs(row['square_error'])<.01
    for k in ('0','2','4','8'):
        v=t['cases'][k]
        assert min(v['min_differences'])>0
        assert not v['possible']['gain'] and not v['possible']['same']
        assert v['possible']['affine']==(k=='8')
        assert v['possible']['square']==(k!='0')
        assert not v['possible']['anchored']
        boxes=v['bounds']
        for mode,e in v['extra_sensor_halfwidth'].items():
            def expand(z):return [((max(l-z,0),min(1,u+z)),y) for (l,u),y in boxes]
            assert compatible(expand(e+1.e-8),mode)
            if e>1e-8:assert not compatible(expand(e-1.e-8),mode)
        for left,right in zip(boxes,boxes[1:]):
            assert all(a[0]>b[1] for a,b in zip(left,right))
    r=t['cases']['4']
    assert .0275<r['extra_sensor_halfwidth']['gain']<.0277
    assert 0<r['extra_sensor_halfwidth']['affine']<.0004
    assert r['gain_required'][0]>=2.74 and r['gain_required'][1]<1.66
    for i in range(3):
        assert abs(np.mean(s['center']['peak'][i])-t['center'][i]['thermal'])<.007
    assert min(s['4']['window_test']['min_differences'])>0
    assert min(s['8']['window_test']['min_differences'])<0
    assert s['4']['window_test']['possible']['gain']
    assert not s['4']['window_test']['possible']['anchored']
    assert not s['2']['peak_test']['possible']['gain']
    print('PASS nominal matching, height, window, rank, failure points and geometric threshold checks')

def test_strokes(d):
    g,m=images(d/'og14.pdf')
    for c,l,r,style in product((100,150,200),(286,288,302,314,322),(450,463,479,488),('line','flat')):
        a=traces(g,c)
        for z in a:
            mid,bottom,top,width=features(z,l,r,style,4,True)
            raw=z[l-286:r-285].mean(axis=1)
            if style=='line':
                baseline=[(raw[0]*(r-x)+raw[-1]*(x-l))/(r-l) for x in range(l,r+1)]
            else:baseline=[(raw[0]+raw[-1])/2]*len(raw)
            center=[max(v-u,0) for v,u in zip(baseline,raw)]
            area=sum((y1+y2)/2 for y1,y2 in zip(center,center[1:]))
            assert abs(area-mid[1])<1e-8
            assert np.all(bottom<=mid) and np.all(top>=mid)
    print('PASS independent trapezoid sum over 240 profiles')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Do not disable assertions.')
    ap=argparse.ArgumentParser()
    ap.add_argument('--inputs',type=Path,default=Path('inputs'))
    ap.add_argument('--data',type=Path,default=Path('results.json'))
    args=ap.parse_args()
    test_math()
    test_data(json.loads(args.data.read_bytes()))
    test_strokes(args.inputs)
