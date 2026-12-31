"""Reproduce aggregate PECan response contrasts. No uploads."""
import argparse
import contextlib
import io
import json
import runpy
import sys
import tempfile
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product, permutations
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import contrast as c
import panels as p

ROOT = Path(__file__).resolve().parent
CHECKPOINT = ROOT / "results.json"


def plots(folder):
    args = sys.argv
    try:
        sys.argv = ["audit_plots.py", str(folder)]
        with contextlib.redirect_stdout(io.StringIO()):
            return SimpleNamespace(**runpy.run_path(str(ROOT / "audit_plots.py")))
    finally:
        sys.argv = args


def directions(d, radius):
    if abs(d) <= 1e-7 and radius == 0:
        return (0,)
    if abs(d) > 2 * radius:
        return (1 if d > 0 else -1,)
    return (-1, 1)  # conservative, including touching intervals


def concordance(x, y, dx, dy):
    # High score and more negative ordinate are concordant.
    lower, upper = 0, 0
    for i, j in combinations(range(len(x)), 2):
        a = directions(x[i] - x[j], dx)
        b = directions(y[j] - y[i], dy)
        scores = [1 + m*n for m,n in product(a,b)]
        lower += min(scores)
        upper += max(scores)
    return [str(F(lower,2)), str(F(upper,2))]


def crosscheck(a):
    # No cross-plot record linkage. Read axes and count each plot on its own.
    assert len(a.heights) == len(a.cs) == 13
    counts = Counter()
    for col, h in zip(a.cs, a.heights):
        rgb = a.w[:, col, :][a.mask[:, col]]
        arm = 'mono' if np.median(rgb[:,0]-rgb[:,1]) > 50 else 'combo'
        counts[arm + ('_R' if h <= -25 else '_N')] += 1
    p.require(counts == dict(mono_R=4, mono_N=1, combo_R=6, combo_N=2), 'Waterfall colours')
    out = dict(waterfall_nominal_arms=dict(counts), axes={}, ranks={}, boxes={})
    for label,z in [('3a',a.heights),('3b',a.y),('S2b',a.sy)]:
        out['axes'][label] = {str(cut):{str(e):list(a.ub(z,cut,e)) for e in (0,2,5)}
                              for cut in (-25,-20)}
    for label,x,y in [('3b',a.x,a.y), ('S2b',np.rint((a.sx-682)/5.21),a.sy)]:
        tests = []
        for dx,dy in [(0,0),(.01,2),(.05,5)]:
            if label=='S2b':
                dx = 0  # fixed integer TPS
            tests.append(dict(dx=dx,dy=dy,credit=concordance(x,y,dx,dy)))
        out['ranks'][label] = dict(pairs=78, tests=tests,
            r=round(float(np.corrcoef(x,y)[0,1]),5))
    for rad in [1,2,3,4,5,6,8]:
        img = a.box(a.rb,a.nb,rad)
        tps = a.box(a.rt,a.nt,rad)
        out['boxes'][str(rad)] = dict(imaging=list(img),tps=list(tps),
           outer_credit_delta=[img[0]-tps[0]-tps[2],img[0]+img[2]-tps[0]])
    return out


def delete_controls(im, tps):
    # Nonresponder columns: monotherapy, then combination by imaging rank.
    d = [sum(i) - sum(t) for i,t in zip(zip(*im),zip(*tps))]
    free = Counter()
    for perm in permutations(zip(*tps)):
        v = [sum(i) - sum(t) for i,t in zip(zip(*im),perm)]
        free[str(F(sum(v)-max(v),40))] += 1
    return {'fixed_arm_delta':[str(F(sum(d)-v,40)) for v in d],
            'unrestricted_worst_deletion_counts':dict(free)}


def weaker_constraints(pts):
    # A post hoc ablation. Keep only treatment counts and selected summaries.
    # Coordinates are held fixed. No participant labels are exported.
    variants = ['means_0.005','means_0.04','means_0.08','pooled_only']
    stats = {k:Counter() for k in variants}
    for ix in combinations(range(13),3):
        n = [(s,t) for i,(s,_,t) in enumerate(pts) if i in ix]
        r = [(s,t) for i,(s,_,t) in enumerate(pts) if i not in ix]
        if sum(t for s,t in n)!=2:
            continue
        e = max(abs(sum(s for s,t in n)/3-2.02),abs(sum(s for s,t in r)/10-3.19))
        z = c.summary(p.payload((r,n)))
        profile = ','.join(z[k]['credit'] for k in ['pooled','cross','drop_only_mono_N'])
        for eps in (.005,.04,.08):
            if e<=eps:
                stats['means_'+str(eps)][profile]+=1
        if 25<=F(z['pooled']['credit'])<=26:
            stats['pooled_only'][profile]+=1
    return {k:dict(v) for k,v in stats.items()}


def study(folder):
    data = p.source(folder)
    pts = p.vectors(data)
    scenarios, checks = p.imaging(pts)
    tps, miss = p.pathology(data)
    a = plots(folder)
    out = c.analyze(tps, miss, scenarios)
    out['partition_counts'] = checks
    out['weaker_constraints'] = weaker_constraints(pts)
    out['chart_checks'] = crosscheck(a)
    out['sensitivity_twice_U'] = {str(r):p.sensitivity(pts,r) for r in [.01,.05,.075,.08,.12,.16]}
    out['quartiles'] = [[round(float(z),4) for z in np.quantile([x for x,t in g],[.25,.75],method='weibull')]
                        for g in p.feasible(pts,.005)[0]]
    p.require(Counter(x for x,arm in tps[0])==Counter(a.pr) and
              Counter(x for x,arm in tps[1])==Counter(a.nr),'TPS group distribution')
    p.require(max(abs(s-x) for s,x in zip(sorted(pt[0] for pt in pts), sorted(a.x))) < .001,
              'X calibration')
    p.require(max(abs(s-y) for s,y in zip(sorted(pt[1] for pt in pts), sorted(a.y))) < .01,
              'Y calibration')
    tm = p.payload(tps)
    tie_counts = c.summary([[int(v==1) for v in row] for row in tm])
    for sign,group in scenarios.items():
        row = out['imaging'][str(sign)]
        d = row['delta']
        row['delete_controls'] = delete_controls(p.payload(group),tm)
        row['cross_share'] = str(F(d['cross']['credit'])/F(d['pooled']['credit']))
        row['hypothetical_tps_tie_breaking'] = {}
        for key in ['pooled','within','cross','drop_only_mono_N']:
            radius=F(tie_counts[key]['credit'])
            row['hypothetical_tps_tie_breaking'][key]=c.bounds(
                (F(d[key]['credit'])+q*radius)/tie_counts[key]['pairs'] for q in [-1,1])
        p.require(F(d['within']['credit'])+F(d['cross']['credit'])==F(d['pooled']['credit']),
                  'Decomposition')
        p.require(F(d['cross']['credit'])==4 and F(d['pooled']['credit'])==F(9+sign,2),
                  'Headline contrast')
        p.require(row['delete_controls']['fixed_arm_delta'][0]==d['drop_only_mono_N']['auc'],
                  'Deletion')
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--inputs',type=Path,default=ROOT/'inputs')
    mode.add_argument('--download',action='store_true',help='GET three fixed public PMC sources into a temporary directory')
    parser.add_argument('--write',action='store_true',help='Save a fresh aggregate result for review')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        folder = args.inputs.resolve()
        if args.download:
            folder = Path(tmp)
            for name,raw in p.source(None).items():
                (folder/name).write_bytes(raw)
        out = study(folder)
    if args.write:
        CHECKPOINT.write_text(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False)+'\n',encoding='utf-8')
    p.require(json.loads(CHECKPOINT.read_text(encoding='utf-8'))==out,'Results differ')
    print('PASS. Source digests, calibrated plots, aggregate ranks, empirical resampling.')
    for k,z in out['imaging'].items():
        keys=['pooled','within','cross','drop_only_mono_N']
        print(k, 'AUC delta', {key:z['delta'][key]['auc'] for key in keys})


if __name__=='__main__':
    main()
