"""Direct witness replay, independent of the polynomial bounds and search.

Run with Python 3.12 from the study directory. The first 56 entries in P
are the individual models. All tests below use integer or interval arithmetic.
The CSV reports decimal approximations only after the decisions are made.
"""
import csv
import gzip
import hashlib
import json
from decimal import Decimal, localcontext
from functools import cache
from itertools import combinations
from math import isqrt, lcm
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

SOURCE_HASH = "e58f51bcadfa46733c1c5c7db07cfc12afc076317cd945494880bf872719ed1c"
MODELS = 56
UNIT = 10**21
RANK_UNIT = 10**40
PAIRS = tuple(combinations(range(MODELS), 2))
MODES = ("rho", "gap", "mae")


def fixed(x):
    n, d = x.as_integer_ratio()
    r, rem = divmod(n * UNIT, d)
    assert rem == 0
    return r


def ranks(x):
    """Twice the ordinary, uncentered midrank, starting with rank one."""
    idx = sorted(range(len(x)), key=x.__getitem__)
    out = [0] * len(idx)
    start = 0
    while start < len(idx):
        stop = start + 1
        while stop < len(idx) and x[idx[stop]] == x[idx[start]]:
            stop += 1
        for k in range(start, stop):
            out[idx[k]] = start + 1 + stop
        start = stop
    total = sum(out)
    assert total == len(x) * (len(x) + 1)
    var = len(x) * sum(t * t for t in out) - total * total
    assert var > 0
    return out, total, var


def correlation(a, b):
    """Inclusive integer enclosure for Spearman correlation times RANK_UNIT."""
    x, sx, vx = a
    y, sy, vy = b
    c = len(x) * sum(m * n for m, n in zip(x, y, strict=True)) - sx * sy
    square, v = (c * RANK_UNIT) ** 2, vx * vy
    lo = isqrt(square // v)
    hi = lo + int(lo * lo * v < square)
    return (-hi, -lo) if c < 0 else (lo, hi)


def archive():
    raw = Path("source/numbers.json.gz").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == SOURCE_HASH
    d = json.loads(gzip.decompress(raw), parse_float=Decimal)
    y = list(map(fixed, d["Y"]))
    switches = list(zip(d["ix"], map(fixed, d["T"]), strict=True))
    assert len(y) == 640 and len(switches) == len(set(d["ix"])) == 53
    assert all(0 <= k < len(y) for k, _ in switches)
    models = d["names"][:MODELS]
    assert len(models) == len(set(models)) == MODELS
    groups = []
    for repeat, split in enumerate(d["F"]):
        assert len(split) == len(y) and set(split) == {0, 1, 2}
        for fold in (0, 1, 2):
            ids = tuple(i for i, v in enumerate(split) if v == fold)
            pred = [tuple(fixed(p[repeat][i]) for i in ids) for p in d["P"][:MODELS]]
            groups.append((ids, pred, [ranks(v) for v in pred]))
    assert sorted(len(g[0]) for g in groups) == [213] * 6 + [214] * 3
    return models, y, switches, groups


def display(a, b, denom):
    with localcontext() as ctx:
        ctx.prec = 32
        return str(Decimal(a + b) / (2 * denom))


def scorer():
    names, original, options, groups = archive()
    common = lcm(*(len(ids) for ids, _, _ in groups))

    @cache
    def totals(mask, absolute):
        y = original.copy()
        for bit, (row, t) in enumerate(options):
            if (mask >> bit) & 1:
                y[row] = t
        low, high = [0] * MODELS, [0] * MODELS
        for ids, predictions, rx in groups:
            target = [y[i] for i in ids]
            if absolute:
                for i, p in enumerate(predictions):
                    err = sum(abs(u - v) for u, v in zip(p, target, strict=True))
                    low[i] += err * (common // len(ids))
                    high[i] = low[i]
            else:
                ry = ranks(target)
                for i, rp in enumerate(rx):
                    a, b = correlation(rp, ry)
                    low[i] += a
                    high[i] += b
        return low, high

    @cache
    def differences(mask, mode):
        absolute = mode == "mae"
        lo, hi = totals(mask, absolute)
        denom = len(groups) * (UNIT * common if absolute else RANK_UNIT)
        cut = denom // 1000 if mode == "gap" else 0
        result = []
        for i, j in PAIRS:
            a, b = lo[i] - hi[j], hi[i] - lo[j]
            assert a <= b
            if a > cut:
                sign = 1
            elif b < -cut:
                sign = -1
            elif cut > 0 and -cut <= a and b <= cut:
                sign = 0
            else:
                raise ArithmeticError(("unresolved interval", mask, mode, i, j, a, b))
            result.append((sign, a, b, denom))
        return result

    @cache
    def changes(mask, mode):
        result = []
        baseline, revised = differences(0, mode), differences(mask, mode)
        for (i, j), pre, post in zip(PAIRS, baseline, revised, strict=True):
            if pre[0] * post[0] == -1:
                result.append((i, j, names[i], names[j], display(*pre[1:]), display(*post[1:])))
        return result

    return changes

def verify(rows):
    changes = scorer()
    output, counts = [], {}
    for row in rows:
        K, mode, budget = int(row["K"]), row["mode"], row["budget"]
        mask, expected = int(row["mask"]), int(row["maximum"])
        key = (K, mode, budget)
        assert key not in counts and K in (47, 53) and mode in MODES, key
        assert 0 <= mask < 1 << K
        if budget == "all":
            assert mask == (1 << K) - 1
        else:
            assert mask.bit_count() <= int(budget) <= K
        found = changes(mask, mode)
        assert len(found) == expected, (key, mask, expected, len(found))
        counts[key] = len(found)
        output.extend((*key, mask, *item) for item in found)
    for K in (47, 53):
        for mode in MODES:
            series = [counts[K, mode, str(t)] for t in range(K + 1)]
            assert series[0] == 0 and series == sorted(series)
            assert counts[K, mode, "all"] <= series[-1]
    assert len(counts) == sum((K + 2) * len(MODES) for K in (47, 53))
    return output


def main():
    with open("frontier.csv", encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    pairs = verify(rows)
    with open("witness_pairs.csv", "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("K mode budget mask i j A B before after".split())
        w.writerows(pairs)
    print(f"Direct checks passed for {len(rows)} rows. Recorded {len(pairs)} strict reversals.")


if __name__ == "__main__":
    main()

