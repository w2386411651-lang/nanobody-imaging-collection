"""Integer lower certificates for ONE fresh three-fold partition.
Each publication must be held out intact. No assigned schedule is read.
The first row number of a connected group identifies it.
Run from the study root with assertions enabled.
"""
import csv
from collections import Counter, defaultdict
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
multiple = read("multiple")
assert Counter(int(x["row"]) for x in multiple) == {228: 2, 447: 2}
assert len({x["doi"] for x in multiple}) == 4
assert {x["doi"] for x in multiple} <= {x["doi"] for x in papers}
quota = Counter((layer[i], old[i][0]) for i in old)
assert all(quota == Counter((layer[i], old[i][t]) for i in old) for t in folds)


def connected(include_multiple):
    by_doi = defaultdict(set)
    for x in papers + (multiple if include_multiple else []):
        by_doi[x["doi"]].add(int(x["row"]))
    assert len(by_doi) == 58
    # Two papers sharing a row must choose the same fold. Components
    # consist of sets, so the connecting row is charged only once.
    pool = list(by_doi.values())
    parts = {}
    while pool:
        block = pool.pop()
        while any(block & s for s in pool):
            other = next(s for s in pool if block & s)
            pool.remove(other)
            block.update(other)
        parts[min(block)] = block
    assert len(parts) == (56 if include_multiple else 58)
    assert sum(map(len, parts.values())) == len(set.union(*parts.values())) == (405 if include_multiple else 403)
    return {q: Counter(layer[i] for i in block) for q, block in parts.items()}


def extra(q, t, room, demand):
    return sum(max(0, n - room[k, t]) for k, n in demand[q].items())


def minimum(ids, demand, floor):
    # Exact one-round minimum for a selected subset of blocks only.
    # The residual capacity in each cell is clipped to zero after saturation.
    # The increase in positive excess on adding q to fold t is then extra().
    # This is at least floor[q], so the sum for the remaining blocks is a bound.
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
        for c, t in sorted((extra(q, t, room, demand), t) for t in folds):
            saved = {k: room[k, t] for k in demand[q]}
            for k, n in demand[q].items():
                room[k, t] = max(0, room[k, t] - n)
            visit(pos + 1, fee + c)
            for k, n in saved.items():
                room[k, t] = n
    visit(0, 0)
    print("First rows", ids, "minimum", best, "search nodes", count)
    return best


def verify(include_multiple, A, B, expected):
    demand = connected(include_multiple)
    floor = {q: min(extra(q, t, quota, demand) for t in folds) for q in demand}
    assert len(set(A + B)) == len(A + B) and set(A + B) <= demand.keys()
    assert sum(floor[q] for q in A) == 15 and sum(floor[q] for q in B) == 7
    x = minimum(A, demand, floor)
    y = minimum(B, demand, floor)
    z = sum(floor[q] for q in demand if q not in A + B)
    # For each cell (stratum, fold) of capacity c, and x,y >= 0,
    # (x+y-c)_+ >= (x-c)_+ + (y-c)_+. Thus exact minima on disjoint
    # subsets of blocks and singleton minima for all other blocks add.
    # Ignoring unmapped rows and global fold totals can only lower cost.
    assert (x, y, z) == expected
    print(len(demand), "blocks; individual bound", sum(floor.values()),
          "improved lower bound", x + y + z)


if __name__ == "__main__":
    verify(False,
           (404, 290, 242, 230, 257, 472, 575, 340, 202, 331, 226, 570),
           (495, 512, 538, 557, 442, 215, 315, 380, 390, 393, 532),
           (18, 9, 48))
    verify(True,
           (404, 290, 242, 226, 257, 472, 340),
           (495, 446, 538, 557, 215, 315, 322, 337, 380, 390, 399, 532),
           (18, 10, 49))
