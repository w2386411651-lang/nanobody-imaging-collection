"""Lower bounds for assigning one simultaneous held-out fold per DOI.
Run from the study directory. Inputs are two CSV files, no assigned schedules.
The group identifier is the smallest row number associated with the DOI.
"""
import csv
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")


def read(f):
    with (Path("source") / (f + ".csv")).open(encoding="utf-8-sig", newline="") as fp:
        return list(csv.DictReader(fp))


strata = read("strata")
papers = read("papers")
folds = range(3)
layer = {int(x["row"]): int(x["stratum"]) for x in strata}
old = {int(x["row"]): tuple(int(x[t]) for t in "abc") for x in strata}
assert len(strata) == len(layer) == 640
assert len({int(x["row"]) for x in papers}) == len(papers) == 403
assert all(set(z) <= set(folds) for z in old.values())
by_doi = defaultdict(list)
for x in papers:
    by_doi[x["doi"]].append(int(x["row"]))
blocks = {min(v): v for v in by_doi.values()
          if all(len({old[i][t] for i in v}) > 1 for t in folds)}
assert len(by_doi) == 58 and len(blocks) == 42
assert sum(map(len, blocks.values())) == 380
quota = Counter((layer[i], old[i][0]) for i in old)
assert all(quota == Counter((layer[i], old[i][t]) for i in old) for t in folds)
demand = {q: Counter(layer[i] for i in v) for q, v in blocks.items()}


def extra(q, t, room):
    return sum(max(0, n - room[k, t]) for k, n in demand[q].items())


# For any number of rounds, select one witness round and fold for each DOI.
# Disjoint row sets imply positive excess on their total loads dominates
# the sum of positive excesses on individual loads.
floor = {q: min(extra(q, t, quota) for t in folds) for q in blocks}
assert sum(floor.values()) == 70


def minimum(ids):
    # Exact one-round minimum for a selected subset of DOIs only.
    # The residual capacity in each cell is clipped to zero after saturation.
    # The increase in positive excess on adding q to fold t is then extra().
    # This is at least floor[q], so the sum for the remaining DOIs is a bound.
    room = quota.copy()
    best = 641
    count = 0

    def visit(pos, fee):
        nonlocal best, count
        count += 1
        if fee + sum(floor[q] for q in ids[pos:]) >= best:
            return
        if pos == len(ids):
            best = fee
            return
        q = ids[pos]
        for c, t in sorted((extra(q, t, room), t) for t in folds):
            saved = {k: room[k, t] for k in demand[q]}
            for k, n in demand[q].items():
                room[k, t] = max(0, room[k, t] - n)
            visit(pos + 1, fee + c)
            for k, n in saved.items():
                room[k, t] = n
    visit(0, 0)
    print("First rows", ids, "minimum", best, "search nodes", count)
    return best


A = (404, 290, 242, 230, 257, 472, 575, 340, 202, 331, 226, 570)
B = (495, 512, 538, 557)
assert len(set(A + B)) == len(A + B)
assert sum(floor[q] for q in A) == 15 and sum(floor[q] for q in B) == 7
assert minimum(A) == 18 and minimum(B) == 8
free = sum(floor[q] for q in blocks if q not in A + B)
assert free == 48 and free + 18 + 8 == 74
print("Lower bounds on total excess: 1 round >= 74, any number of rounds >= 70")
