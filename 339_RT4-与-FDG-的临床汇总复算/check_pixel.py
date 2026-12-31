"""Independent weighted-area audit of RT4 Figure 6C. No image or point data exported.

Run: python check_pixel.py inputs/rt4.pdf
Dependencies: numpy, pypdf, Pillow. The original, unresampled embedded image
is required. This is a conditional lower bound, not an estimate of the total.
"""
import argparse
from collections import Counter
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

import numpy as np
import PIL
import pypdf

SOURCE = '4066edd709dfd4fc4d730fb893b0fbca641787fb782cc1d123c74c921f6d191d'
UNIT = 1_000_000
# Centerlines of axis-end tick marks on the embedded raster, in pixels.
X2, X10, Y0, Y60 = 122.5, 733., 1354.5, 899.5
TOP, LEFT, BOTTOM, RIGHT = 901, 130, 1349, 740
NAVY = (37, 49, 95)


def load_panel(path):
    data = path.read_bytes()
    if sha256(data).hexdigest() != SOURCE:
        raise ValueError('Different PDF. Recheck calibration before proceeding.')
    im = pypdf.PdfReader(BytesIO(data)).pages[10].images[0].image
    if im.size != (1181, 1466) or im.mode != 'RGB':
        raise ValueError('Embedded Figure 6 raster changed.')
    roi = np.asarray(im)[TOP:BOTTOM, LEFT:RIGHT].astype(np.int16)
    return np.max(np.abs(roi - NAVY), axis=2)


def color_support(delta, tol):
    # Even for exact navy, omit thin fringes and isolated hits. At least 6
    # pixels in a 3x3 patch must pass the per-channel cutoff, including self.
    match = delta <= tol
    patches = np.lib.stride_tricks.sliding_window_view(np.pad(match, 1), (3, 3))
    return match & (patches.sum(axis=(2, 3)) >= 6)


def favorable(shape, radius, error, factor):
    # For any marker containing this pixel, its center can shift by up to R
    # in each direction. Tick locations can move independently by +/- error.
    # Numerators and denominators are bounded separately for extra slack.
    y, x = np.indices(shape)
    lower_rt4 = 60 * (Y0 - error - (y + TOP + radius)) / (Y0 - Y60 + 2 * error)
    upper_fdg = 2 + 8 * (x + LEFT + radius - X2 + error) / (X10 - X2 - 2 * error)
    # Only positive RT4 lower numerators can pass since upper_fdg > 0.
    return lower_rt4 > factor * upper_fdg


def weights(mask, radius):
    """Integer feasible solution of a fractional disk-cover dual.

    A continuous disk of radius R fits in a disk on the nearest pixel center
    of radius R+sqrt(0.5). Use 0.708 for an upward bound. All enlarged
    disks get UNIT capacity, including those crossing the crop. Each pixel
    receives the smallest evenly split residual capacity of all covering
    disks. Repeating can improve the bound, never compromising feasibility.
    """
    expanded = radius + 0.708
    pad = int(np.ceil(expanded))
    width = mask.shape[1] + 2 * pad
    t = np.arange(-pad, pad + 1)
    oy, ox = np.nonzero(t[:, None] ** 2 + t ** 2 <= expanded ** 2)
    py, px = np.nonzero(mask)
    # Each row indexes every enlarged disk covering one counted pixel.
    cells = ((py * width + px)[:, None] + (oy * width + ox)[None, :]).astype(np.int32)
    remaining = np.full((mask.shape[0] + 2 * pad) * width, UNIT, dtype=np.int64)
    values = np.zeros(len(py), dtype=np.int64)
    active = np.arange(len(py))
    for _ in range(30):
        if len(active) == 0:
            break
        ids = cells[active]
        counts = np.bincount(ids.ravel(), minlength=len(remaining))
        increment = (remaining // np.maximum(counts, 1))[ids].min(axis=1)
        values[active] += increment
        np.add.at(remaining, ids, -increment[:, None])
        active = active[increment > 0]
    if remaining.min() < 0:
        raise AssertionError('Disk capacity exceeded.')
    out = np.zeros_like(mask, dtype=np.int64)
    out[py, px] = values
    return out


def check_capacity(w, radius):
    # A separate direct convolution certifies every disk, including padded
    # centers outside the crop. All operations are integer except radius.
    expanded = radius + 0.708
    pad = int(np.ceil(expanded))
    a = np.zeros((w.shape[0] + 2 * pad, w.shape[1] + 2 * pad), dtype=np.int64)
    for j in range(2 * pad + 1):
        for k in range(2 * pad + 1):
            if (j - pad) ** 2 + (k - pad) ** 2 <= expanded ** 2:
                a[j:j+w.shape[0], k:k+w.shape[1]] += w
    if a.max() > UNIT:
        raise AssertionError('Independent coverage test failed.')
    return int(a.max())


def separate(w, radius):
    """Union row runs within 2R, so each true disk contributes to <=1 group."""
    change = np.diff(np.pad((w > 0).astype(np.int8), ((0, 0), (1, 1))), axis=1)
    y, left = np.where(change == 1)
    right = np.where(change == -1)[1] - 1
    parent = list(range(len(y)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    starts = np.searchsorted(y, y - 2 * radius)
    for i, start in enumerate(starts):
        sl = slice(start, i)
        dist_x = np.maximum(0, np.maximum(left[i] - right[sl], left[sl] - right[i]))
        d2 = (y[sl] - y[i]) ** 2 + dist_x ** 2
        for j in np.flatnonzero(d2 <= (2 * radius) ** 2) + start:
            parent[find(i)] = find(int(j))
    totals = Counter()
    for i, row in enumerate(y):
        totals[find(i)] += int(w[row, left[i]:right[i]+1].sum())
    if sum(totals.values()) != w.sum():
        raise AssertionError('Weight mismatch.')
    return len(totals), sum((v + UNIT - 1) // UNIT for v in totals.values())


def audit(mask, radius, error, tol, factor):
    evidence = mask & favorable(mask.shape, radius, error, factor)
    w = weights(evidence, radius)
    peak = check_capacity(w, radius)
    parts, lower = separate(w, radius)
    return dict(radius_px=radius, tick_error_px=error, rgb_tolerance=tol,
                strict_rt4_over_fdg_factor=factor, eligible_pixels=int(evidence.sum()),
                total_weight=int(w.sum()), peak_enlarged_disk_weight=peak,
                lower_without_partition=(int(w.sum())+UNIT-1)//UNIT,
                separated_groups=parts, distinct_marker_lower_bound=lower)


def self_test():
    y, x = np.indices((58, 81))
    for rad in (6, 7, 10):
        # Continuous centers, clipped edges, overlapping and coincident disks.
        centers = [(-1.5, 2.25), (20.3, 24.5), (25, 28), (25, 28), (57.5, 80)]
        disks = [(y - cy)**2 + (x - cx)**2 <= rad**2 for cy, cx in centers]
        for n in range(1, len(disks) + 1):
            w = weights(np.logical_or.reduce(disks[:n]), rad)
            check_capacity(w, rad)
            if separate(w, rad)[1] > len(set(centers[:n])):
                raise AssertionError('Synthetic lower bound exceeds distinct disks.')
        isolated = weights(disks[0] | disks[-1], rad)
        if separate(isolated, rad)[1] != 2:
            raise AssertionError('Isolated disks test failed.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pdf', type=Path)
    args = parser.parse_args()
    self_test()
    delta = load_panel(args.pdf)
    exact = color_support(delta, 0)
    if (delta == 0).sum() != 5995:
        raise ValueError('Different color decoding. Verify before use.')
    results = [audit(exact, 7, 2, 0, 1)]
    for radius, error, tol, factor in (
        (6, 2, 0, 1), (8, 2, 0, 1), (9, 2, 0, 1), (10, 2, 0, 1),
        (7, 4, 0, 1), (10, 5, 0, 1), (7, 2, 2, 1), (7, 2, 6, 1),
        (7, 2, 0, 2), (10, 5, 0, 2)
    ):
        mask = exact if tol == 0 else color_support(delta, tol)
        results.append(audit(mask, radius, error, tol, factor))
    print(json.dumps(dict(
        source_sha256=SOURCE, page=11, panel='6C',
        method='weighted navy pixel area under continuous disk capacity constraints',
        versions=dict(numpy=np.__version__, Pillow=PIL.__version__, pypdf=pypdf.__version__),
        assumptions=[
            'Each eligible navy pixel belongs to a marker within the radius bound.',
            'Axes are linear and tick centers lie within the stated tolerances.',
            'Only if each marker represents a different jointly detected lesion does the bound count such lesions.',
            'No sample size, patient mapping, or clinical effect is inferred.'
        ],
        exact_navy_pixels=int((delta == 0).sum()), supported_exact_pixels=int(exact.sum()),
        weight_per_marker=UNIT, synthetic_tests='passed',
        primary=results[0], sensitivity=results[1:]), indent=2))


if __name__ == '__main__':
    main()
