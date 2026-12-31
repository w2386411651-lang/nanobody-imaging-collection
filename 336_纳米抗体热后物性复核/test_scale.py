"""Validate the post-hoc common-factor checks by exhaustive subset enumeration."""
from itertools import combinations,combinations_with_replacement
import json,sys,math
from pathlib import Path
from area import trimmed,scaling,limits,dots
from PIL import Image
import argparse

parser=argparse.ArgumentParser()
parser.add_argument('--inputs',type=Path,default=Path('inputs'))
parser.add_argument('--data',type=Path,default=Path('results.json'))
args=parser.parse_args()
if not __debug__:raise SystemExit('Run with assertions enabled.')
def ratio(xs):return max(1,max(a for a,b in xs)/min(b for a,b in xs))
def brute(ivs,k):
    return min(ratio(h) for h in combinations(ivs,len(ivs)-k))
n=0
for ivs in combinations_with_replacement(list(combinations_with_replacement((1,2,3,4),2)),5):
    for k in range(5):
        assert abs(trimmed(ivs,k)-brute(ivs,k))<1e-12
        n+=1
    for q,expect in scaling(ivs)['outside'].items():
        q=float(q)
        assert min(k for k in range(5) if brute(ivs,k)<=q*q)==expect
r=json.loads(args.data.read_bytes())['areas']
Image.MAX_IMAGE_PIXELS=135000000
with Image.open(args.inputs/'fricke_s5.tif') as im:
    top,ax,ay=dots(im,0)
    bottom,bx,by=dots(im,6663)
assert len(top)==len(bottom)==31
assert all(sum(math.hypot(a-x,b-y)<=2 for a,b in bottom)==1 for x,y in top)
for panel,h,v in [(top,ax,ay),(bottom,bx,by)]:
    def interval(xx,yy):
        extremes=[(1+(yy+dy-v[1])/v[0])/(1+(xx+dx-h[1])/h[0])
                  for dx in (-55,55) for dy in (-55,55)]
        return (min(extremes),max(extremes))
    ivs=[interval(*pt) for pt in panel]
    assert ratio(ivs)>7.7
    for k in [1,2,3,5]:
        y=brute(ivs,k)
        assert abs(trimmed(ivs,k)-y)<1e-12
        if panel==top:
            assert abs(y-r['55']['best_spread_after_omitting'][str(k)])<1e-10
    if panel==top:
        for q,c in r['55']['scale']['outside'].items():
            q=float(q)
            # Independent count. For each lower edge, allow a common
            # multiplicative window with upper/lower <= q squared.
            out=min(sum(a>z*q*q or b<z for a,b in ivs) for _,z in ivs)
            assert out==c
    print('Panel, spread and exclusions', round(ratio(ivs),5),scaling(ivs)['outside'])
print('PASS',n,'small interval trim checks. Both raw panels checked.')
