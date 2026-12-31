"""Replay historical same-fold concordance from two frozen inputs only.

Run python -B check_history.py to compare all 112 reported values.
With --scores-only, bypass the report and print just the replay.
"""
from collections import Counter, defaultdict
import csv
from decimal import Decimal
from fractions import Fraction
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def checked(name, expected):
    value = (ROOT / "source" / name).read_bytes()
    assert hashlib.sha256(value).hexdigest() == expected, name
    return value


def load():
    raw = checked("numbers.json.gz", "e58f51bcadfa46733c1c5c7db07cfc12afc076317cd945494880bf872719ed1c")
    data = json.loads(gzip.decompress(raw), parse_float=Decimal)
    y, folds = data["Y"], data["F"]
    names, pred = data["names"][:56], data["P"][:56]
    assert len(names) == len(set(names)) == len(pred) == 56
    assert len(y) == 640 and len(folds) == 3
    assert all(Counter(f) == {0: 214, 1: 213, 2: 213} for f in folds)
    assert all(len(p) == 3 and all(len(v) == len(y) for v in p) for p in pred)
    text = checked("papers.csv", "bbcf5668bda77969bdd69809998a595eb3a15c93eac5c07edfb146f10f03172b")
    papers = {}
    for row in csv.DictReader(text.decode("utf-8-sig").splitlines()):
        i = int(row["row"]) - 1
        assert 0 <= i < len(y) and i not in papers
        papers[i] = (row["doi"], row["method"])
    assert len(papers) == 403 and len({d for d, _ in papers.values()}) == 58
    return y, folds, names, pred, papers


def replay():
    y, folds, names, pred, papers = load()
    # Compare only within the nine original test folds. Keys put the
    # record with higher measured temperature first, irrespective of index.
    groups = defaultdict(list)
    for i, block in papers.items():
        groups[block].append(i)
    totals = Counter()
    for block, rows in groups.items():
        for i, j in combinations(rows, 2):
            if y[i] != y[j]:
                totals[block] += 1
    observed = defaultdict(lambda: defaultdict(list))
    for repeat, labels in enumerate(folds):
        bins = defaultdict(list)
        for i, block in papers.items():
            bins[block, labels[i]].append(i)
        for (block, _), rows in bins.items():
            for i, j in combinations(rows, 2):
                if y[i] != y[j]:
                    pair = (i, j) if y[i] > y[j] else (j, i)
                    observed[block][pair].append(repeat)
    counts = Counter(len(r) for block in observed.values() for r in block.values())
    n = sum(counts.values())
    counts[0] = sum(totals.values()) - n
    print("Sources, groups, groups with >=2 records, distinct-temperature groups, observed groups:",
          len({d for d, _ in groups}), len(groups), sum(len(g) >= 2 for g in groups.values()),
          len(totals), len(observed))
    print("Distinct-temperature pairs, observed pairs, opportunities:", sum(totals.values()), n,
          sum(k * v for k, v in counts.items()))
    print("Pair multiplicity:", dict(sorted(counts.items())))
    scores = {}
    for name, p in zip(names, pred, strict=True):
        per_group = []
        total = 0
        for block, pairs in observed.items():
            assert 0 < len(pairs) <= totals[block]
            ticks = 0
            for (hi, lo), repeats in pairs.items():
                assert 1 <= len(set(repeats)) == len(repeats) <= 3
                # Twelve units per pair, enough for half credit and one to three repeats.
                for r in repeats:
                    x, z = p[r][hi], p[r][lo]
                    ticks += (2 if x > z else 1 if x == z else 0) * (6 // len(repeats))
            total += ticks
            per_group.append(Fraction(ticks, 12 * len(pairs)))
        scores[name] = (sum(per_group) / len(per_group), Fraction(total, 12 * n))
    return scores


def check(scores):
    seen = set()
    with (ROOT / "history.csv").open(encoding="utf-8-sig", newline="") as table:
        for row in csv.DictReader(table):
            name = row["model"]
            assert name not in seen and name in scores, name
            seen.add(name)
            for col, exact in zip(("common_block", "common_pair"), scores[name], strict=True):
                reported = Fraction(row[col])
                assert abs(reported - exact) <= Fraction(1, 10**12), (name, col, reported, exact)
    assert seen == set(scores)
    print("Verified all 112 entries against exact rational scores.")


def main():
    if sys.argv[1:] not in ([], ["--scores-only"]):
        raise SystemExit("Usage: python -B check_history.py [--scores-only]")
    scores = replay()
    for j, col in enumerate(("common_block", "common_pair")):
        print(col, "top scores (equal values receive equal ranks)")
        for m in sorted(scores, key=lambda x: (-scores[x][j], x)):
            rank = 1 + sum(v[j] > scores[m][j] for v in scores.values())
            if rank <= 5 or m in {"SVR/esm1b", "GPR/esm1b", "GPR/esm2_t30", "SVR/esm2_t30", "GPR/vhse"}:
                print(rank, m, f"{float(scores[m][j]):.12f}")
    if not sys.argv[1:]:
        check(scores)
    else:
        print("Replay only. No reported values checked.")


if __name__ == "__main__":
    main()
