"""Stand-alone pair census and exhaustive finite checks. Python 3.12, standard library.
No implementation of the proposed split generator is imported or executed.
Run python -B verify_design.py. This program reads three anonymous CSV files.
"""
import csv
import hashlib
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ROOT = Path(__file__).resolve().parent
DIGEST = "91a487bb7085f1172e10a2332ecafee5dbf7f24bd97f3f1eaf2228499b583d3f"
D = range(3)


def table(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def criterion_interval(n):
    q, r = divmod(n, 9)
    return (2*q + max(0, (r+2)//3 - 1), 2*q + r//3)


def pair_counts(codes):
    counts = [0] * 4
    joints = [0] * 3
    for (a, b, c), (i, j, k) in combinations(codes, 2):
        x, y, z = (a == i), (b == j), (c == k)
        counts[x + y + z] += 1
        joints[0] += x and y
        joints[1] += x and z
        joints[2] += y and z
    # Each double hit incurs one extra unit in this identity.
    total = sum(h * v for h, v in enumerate(counts))
    assert 3*(total - sum(counts[1:])) == 2*sum(joints) + counts[2]
    return counts, joints


def verify_archive():
    raw = ROOT / "source/strata.csv"
    assert hashlib.sha256(raw.read_bytes()).hexdigest() == DIGEST
    inputs, report = table("source/strata.csv"), table("quota.csv")
    assignments = table("folds.csv")
    assert len(inputs) == len(assignments) == 640
    strata = defaultdict(list)
    for idx, (s, f) in enumerate(zip(inputs, assignments, strict=True), 1):
        assert s["row"] == f["row"] == str(idx)
        assert s["stratum"] == f["stratum"]
        before = tuple(int(s[k]) for k in "abc")
        assert before == tuple(int(f["old"+k]) for k in "123")
        after = tuple(int(f["new"+k]) for k in "123")
        assert all(x in D for x in before + after)
        assert sum(after) % 3 == 0
        for block in (s["stratum"], "total"):
            strata[block].append((before, after))
    assert len(strata) == len(report) == 39
    assert set(strata) == {r["group"] for r in report}
    local = Counter()
    for row in report:
        key = row["group"]
        q = {k: int(v) for k, v in row.items() if k != "group"}
        before, after = zip(*strata[key])
        n = len(before)
        assert q["n"] == n and q["pairs"] == comb(n, 2)
        quota = tuple(q["m"+str(i)] for i in D)
        assert max(quota) - min(quota) <= 1 and sum(quota) == n
        for column in (*zip(*before), *zip(*after)):
            assert tuple(column.count(i) for i in D) == quota
        if key == "total":
            assert quota == (214, 213, 213)
        old, jo = pair_counts(before)
        new, jn = pair_counts(after)
        assert old == [q["original"+str(i)] for i in range(4)]
        assert new == [q["new"+str(i)] for i in range(4)]
        assert jo == [q["orig"+k] for k in ("12", "13", "23")]
        assert jn == [q["new"+k] for k in ("12", "13", "23")]
        # Convexity lower bound on a two-round intersection over nine cells.
        cells = [n//9 + (i < n%9) for i in range(9)]
        lower = sum(comb(c, 2) for c in cells)
        upper = 3*sum(comb(v, 2) for v in quota) - 2*lower
        assert jn == [lower]*3 and new[2] == 0
        assert min(jo) >= lower
        assert sum(new[1:]) == upper == q["optimum"]
        assert sum(old[1:]) == q["original"] <= upper
        assert old[0] - new[0] == q["gain"]
        for a, b in combinations(D, 2):
            freq = Counter((w[a], w[b]) for w in after)
            assert sorted(freq[p] for p in product(D, repeat=2)) == sorted(cells)
        codes = Counter(after)
        assert all(codes[i, i, i] == q["d"+str(i)] for i in D)
        assert all(codes[i, (i+1)%3, (i+2)%3] == q["A"] for i in D)
        assert all(codes[i, (i+2)%3, (i+1)%3] == q["B"] for i in D)
        assert (q["L"], q["H"]) == criterion_interval(n)
        assert q["L"] <= q["A"] + q["B"] <= q["H"]
        if key == "total":
            print("All pairs by hits 0/1/2/3:", old, "->", new)
            print("Global optimum:", upper, "of", comb(n, 2))
        else:
            local.update(q)
    print("38 strata:", local["original"], "->", local["optimum"], "of", local["pairs"])
    print("Sum of local intervals:", local["L"], local["H"])

def latin_squares():
    # Exhaust all triples of independently permuted rows.
    squares = set()
    for rows in product(permutations(D), repeat=3):
        if all(len(set(c)) == 3 for c in zip(*rows)):
            squares.add(tuple(v for row in rows for v in row))
    affine = {tuple((a*x+b*y+c) % 3 for x, y in product(D, repeat=2))
              for a, b in product((1, 2), repeat=2) for c in D}
    assert squares == affine and len(squares) == 12
    return sorted(squares)


def add(a, b):
    return tuple(x+y for x, y in zip(a, b, strict=True))


def balanced(t):
    return max(t) - min(t) <= 1


def finite_check(limit=18):
    """Exhaust attainable profiles in a different way from the interval test.

    Global equality for n>=9 requires all nine cells in the first two
    coordinates to occur. Zero double hits fixes the third symbol in each
    cell. It must form a Latin square. Within any one stratum, equality
    requires its nine counts to differ by at most one. Enumerate all such
    count patterns for every square and combine them by integer addition.
    This enumeration uses neither the interval nor transversal counts.
    """
    squares = latin_squares()
    possible = [defaultdict(list) for _ in squares]
    for n in range(1, limit + 1):
        for extra in combinations(range(9), n%9):
            cells = tuple(n//9 + (v in extra) for v in range(9))
            margin = tuple(sum(cells[3*i:3*i+3]) for i in D)
            if not balanced(margin) or margin != tuple(sum(cells[i::3]) for i in D):
                continue
            for j, square in enumerate(squares):
                symbols = tuple(sum(cells[i] for i, v in enumerate(square) if v == k)
                                for k in D)
                if symbols == margin:
                    possible[j][margin].append(cells)

    @lru_cache(None)
    def sums(j, blocks):
        if not blocks:
            return ((0,)*9,)
        tail = sums(j, blocks[:-1])
        return {add(s, c) for c in possible[j][blocks[-1]] for s in tail}

    caps = sorted((c for c in product(range((limit+2)//3+1), repeat=3)
                   if 0 < sum(c) <= limit and balanced(c)), key=lambda c: (sum(c), c))
    stats = Counter()

    def visit(blocks, start, total, low, high):
        n = sum(total)
        if n >= 9 and balanced(total):
            lo, hi = criterion_interval(n)
            predicted = max(lo, low) <= min(hi, high)
            # All Latin squares are examined even when the first succeeds.
            successful = [j for j in range(len(squares))
                          if any(balanced(c) for c in sums(j, blocks))]
            assert bool(successful) == predicted, (blocks, successful, predicted)
            stats[predicted] += 1
        # Order strata by size and quota to avoid permutations of the same instance.
        for i in range(start, len(caps)):
            c = caps[i]
            if sum(c) + n > limit:
                break
            lo, hi = criterion_interval(sum(c))
            visit(blocks + (c,), i, add(total, c), low+lo, high+hi)
    visit((), 0, (0,0,0), 0, 0)
    print("12 Latin squares, all affine. Quota multisets for N=9..%d:" % limit,
          sum(stats.values()), "feasible:", stats[True], "infeasible:", stats[False])
    if limit == 18:
        assert sum(stats.values()) == 22033
    print("No counterexample in these finite checks.")


if __name__ == "__main__":
    verify_archive()
    finite_check()

