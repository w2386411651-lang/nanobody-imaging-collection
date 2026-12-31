"""Read paired gray-circle marks from Figure 3B/C of DOI 10.1016/j.bbagen.2017.06.014.

Usage: python -B kunz.py inputs/kunz17.pdf
Requires pypdf, Pillow, numpy. Results are anonymous and aggregate.
The calculation concerns image-reading intervals, not confidence intervals.
"""
import argparse
import hashlib
import io
import itertools
import json
import logging
import math
from pathlib import Path

import numpy as np
import pypdf

SHA256 = "b17e90867293b9c95a437b7aeb8af9647124d0d7898cf734bd1cd1b07d8ffcf9"
PANELS = ((1204, 73.5, 555, 86, 427), (147, 802, 1283.5, 815, 1142))
CUTS = (80, 85, 100, 120, 135)
N = 8
PAIRS = list(itertools.combinations(range(N), 2))


def groups(v):
    return [g for g in np.split(v, np.flatnonzero(np.diff(v) > 1) + 1) if len(g)]


def load(path):
    pdf = Path(path).read_bytes()
    if hashlib.sha256(pdf).hexdigest() != SHA256:
        raise ValueError("Calibrated version needed. Re-examine the image if the PDF changes.")
    logging.getLogger("pypdf").setLevel(logging.ERROR)
    page = pypdf.PdfReader(io.BytesIO(pdf)).pages[18]
    image = np.asarray(page.images[1].image)
    if image.shape != (1353, 2096, 3):
        raise ValueError("Unexpected raster.")
    return image


def ticks(image, params):
    # Axes were localized by visual inspection of the unchanged native image.
    x, t, b, lo, hi = params
    y = math.ceil(b)
    pix = image[y+2:y+5, x+24:x+856].max(axis=2)
    raw = np.flatnonzero((pix < 100).sum(axis=0) >= 2) + x + 24
    centers = [int(round(np.mean(g))) for g in groups(raw)]
    if len(centers) != N or max(abs(np.diff(centers)-108)) > 2:
        raise ValueError("Unexpected horizontal ticks.")
    first, last = int(t)-2, y+4
    pix = image[first:last, x-8:x-1].max(axis=2)
    v = np.flatnonzero((pix < 120).sum(axis=1) >= 5) + first
    yt = [float(np.mean(g)) for g in groups(v)]
    if len(yt) != N or max(abs(yt - np.linspace(t, b, N))) > 2:
        raise ValueError("Unexpected vertical ticks.")
    return centers


def marked_extent(image, params, x, cutoff):
    # The windows include full gray marks and visible error bars. When a red
    # mark overlaps, use the *whole* ink span rather than estimating a center.
    lo, hi = params[3:]
    roi = image[lo:hi, x-10:x+11].astype(np.int16)
    dark = roi.max(axis=2) < cutoff
    red = (roi[:, :, 0] - roi[:, :, 1] > 100) & (roi[:, :, 0] > 130)
    runs = [q for q in groups(np.flatnonzero(dark.any(axis=1))) if len(q) >= 10]
    if len(runs) not in (1, 2) or sum(red[q].any() for q in runs) != 1:
        raise ValueError("Unresolved marks outside expected range.")
    if runs[0][0] <= 1 or runs[-1][-1] >= hi-lo-2:
        raise ValueError("Clipped ink.")
    selected = runs[0] if len(runs) == 1 else next(q for q in runs if not red[q].any())
    return (lo + int(selected[0]), lo + int(selected[-1])), (
        lo + int(runs[0][0]), lo + int(runs[-1][-1])), len(runs) == 1


def envelope(image):
    marks, all_ink, merged = [], [], []
    for params in PANELS:
        gray, full = [], []
        for x in ticks(image, params):
            options = [marked_extent(image, params, x+dx, cut)
                       for dx in (-1, 0, 1) for cut in CUTS]
            if len({q[2] for q in options}) != 1:
                raise ValueError("Color classification inconsistent across settings.")
            merged.append(options[0][2])
            for k, target in enumerate((gray, full)):
                target.append((min(q[k][0] for q in options), max(q[k][1] for q in options)))
        marks.append(gray)
        all_ink.append(full)
    return marks, all_ink, sum(merged)


def required(intervals, d):
    # Lower pixel-y means a larger reading. Equality of interval endpoints
    # allows a tie and cannot force a strict direction.
    out = []
    for i, j in PAIRS:
        out.append(int(intervals[i][1]+2*d < intervals[j][0]) -
                   int(intervals[j][1]+2*d < intervals[i][0]))
    return out


def strict(intervals, d):
    # An ordering of nondegenerate continuous intervals has strictly
    # increasing representatives iff no earlier lower endpoint is >=
    # a later upper endpoint. Check all permutations independently.
    orders = []
    lo = [a-d for a, b in intervals]
    hi = [b+d for a, b in intervals]
    for perm in itertools.permutations(range(N)):
        limit = -math.inf
        for j in perm:
            if limit >= hi[j]:
                break
            limit = max(limit, lo[j])
        else:
            rank = [perm.index(j) for j in range(N)]
            orders.append(sum(1 << k for k, (i, j) in enumerate(PAIRS) if rank[i] < rank[j]))
    return orders


def weak(intervals, d):
    # Exhaustive ordered partitions. A tie block must have nonempty
    # intersection and the sequence of intersections must allow a strictly
    # increasing choice. Blocks may be singletons in the geometric sense.
    def visit(left, last, blocks):
        if not left:
            rank = {j: k for k, block in enumerate(blocks) for j in block}
            m = sum(1 << k for k, (i, j) in enumerate(PAIRS) if rank[i] < rank[j])
            r = sum(1 << k for k, (i, j) in enumerate(PAIRS) if rank[i] > rank[j])
            yield m, r, len(blocks) == N
            return
        earliest = min(intervals[i][1]+d for i in left)
        eligible = [i for i in left if intervals[i][0]-d <= earliest]
        for k in range(1, len(eligible)+1):
            for block in itertools.combinations(eligible, k):
                lo = max(intervals[i][0]-d for i in block)
                hi = min(intervals[i][1]+d for i in block)
                if lo > hi or last >= hi:
                    continue
                rem = left-set(block)
                if any(intervals[j][1]+d <= lo for j in rem):
                    continue
                yield from visit(rem, max(last, lo), blocks+[block])
    return list(visit(set(range(N)), -math.inf, []))


def departures(edges):
    # Minimum number of objects to omit so a common weakly increasing
    # sequence is possible in each panel. Check union of forced orders
    # for directed cycles after each omission set.
    nodes = set(range(N))
    for k in range(N+1):
        candidates = 0
        for omit in itertools.combinations(range(N), k):
            rest = nodes - set(omit)
            while rest:
                ready = rest - {j for i, j in edges if i in rest and j in rest}
                if not ready:
                    break
                rest -= ready
            if not rest:
                candidates += 1
        if candidates:
            return k, candidates


def assess(panels, d):
    a, b = (required(part, d) for part in panels)
    fixed = sum(x*y < 0 for x, y in zip(a, b))
    same = sum(x*y > 0 for x, y in zip(a, b))
    edges = {pair if v > 0 else pair[::-1] for vlist in (a, b)
             for pair, v in zip(PAIRS, vlist) if v}
    dropped, ways = departures(edges)
    s, t = (strict(part, d) for part in panels)
    low, high = len(PAIRS), 0
    for i in s:
        counts = [(i ^ j).bit_count() for j in t]
        low, high = min(low, min(counts)), max(high, max(counts))
    if low < fixed or high > len(PAIRS)-same:
        raise AssertionError("Permutation contradiction.")
    wlow, whigh = low, high
    wcounts = None
    if low != fixed or d == 2:
        w, z = (weak(part, d) for part in panels)
        wcounts = [len(w), len(z)]
        for u, r in ((w, s), (z, t)):
            if {f for f, _, distinct in u if distinct} != set(r):
                raise AssertionError("Two independent order tests disagree.")
        for f, r, _ in w:
            values = [((f & y) | (r & x)).bit_count() for x, y, _ in z]
            wlow, whigh = min(wlow, min(values)), max(whigh, max(values))
    # A tied block in a feasible order can be split by a sufficiently
    # small perturbation. More generally every forced-strict DAG can be
    # respected if we break any ties in endpoint-consistent order. Thus
    # already strict comparisons need never flip when breaking ties.
    if whigh > high:
        raise AssertionError("Weak extremum differs.")
    if (dropped == 0) != (wlow == 0):
        raise AssertionError("Order and graph tests disagree.")
    return dict(padding_px=d, individually_forced_reversals=fixed, forced_same=same,
                undecided=len(PAIRS)-fixed-same, strict_orders=[len(s), len(t)],
                strict_reversal_range=[low, high], weak_orders_enumerated=wcounts,
                reversal_range_ties_allowed=[wlow, whigh],
                min_omissions_for_common_order=dropped, ways_at_minimum=ways)


def calibration(panels, padding=2, error=2):
    # Worst-case individual pixel intervals with endpoints varied jointly
    # at four possible tick extremes, then relaxed across observations.
    box = []
    for params, intervals in zip(PANELS, panels):
        _, t, b, _, _ = params
        bounds = []
        for lo, hi in intervals:
            values = [75-35*(y-(t+u))/((b+v)-(t+u))
                      for y in (lo-padding, hi+padding)
                      for u, v in itertools.product((-error, error), repeat=2)]
            bounds.append((min(values), max(values)))
        box.append(bounds)
    diffs = [(l-y, h-x) for (l, h), (x, y) in zip(*box)]
    return dict(tick_uncertainty_px=error, padding_px=padding,
                dye_above_lower=sum(l > 0 for l, h in diffs),
                intrinsic_above_lower=sum(h < 0 for l, h in diffs),
                mean_signed_degC_outer=[sum(vals)/N for vals in zip(*diffs)],
                mean_absolute_degC_outer=[sum(max(l, -h, 0) for l, h in diffs)/N,
                                          sum(max(abs(l), abs(h)) for l, h in diffs)/N],
                count_abs_gt5_lower=sum(max(l, -h, 0) > 5 for l, h in diffs))


def analyze(path):
    marks, full, merged = envelope(load(path))
    results = [assess(marks, d) for d in (2, 9, 16, 23, 30)]
    # Ignoring the distinction between both series may vastly widen the
    # intervals. Require no support for a reversal under that scenario.
    blind = assess(full, 2)
    return dict(source_sha256=SHA256, page=19, panels="3B and 3C", n=N,
                different_pairs=len(PAIRS), merged_markers_of_16=merged,
                color_cutoffs=CUTS, x_variation_px=1, marker_and_whisker_bounds=results,
                no_color_attribution=blind, scale=calibration(marks))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("pdf", type=Path)
    print(json.dumps(analyze(cli.parse_args().pdf), indent=2, allow_nan=False))
