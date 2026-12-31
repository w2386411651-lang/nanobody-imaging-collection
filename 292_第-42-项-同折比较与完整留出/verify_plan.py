"""Independent verification of the two supplementary schedules from five CSVs.
Run python -B verify_plan.py. No numerical libraries or upstream code required.
Use exact counts, with all members of each DOI-method group included.
"""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path
import csv

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
FOLDS = (0, 1, 2)
ROW = set(range(1, 641))


def read(path, header, digest=None):
    p = ROOT / path
    if digest is not None:
        assert sha256(p.read_bytes()).hexdigest() == digest, path
    with p.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == header.split(), path
        table = list(reader)
    assert all(None not in r and None not in r.values() for r in table)
    return table


def partition(table, fields):
    codes = {int(r["row"]): tuple(int(r[t]) for t in fields) for r in table}
    assert len(codes) == len(table) == 640 and set(codes) == ROW
    assert all(set(x) <= set(FOLDS) and len(x) == 3 for x in codes.values())
    for col in zip(*codes.values()):
        assert tuple(col.count(t) for t in FOLDS) == (214, 213, 213)
    return codes


def capacity(word, members, r):
    return Counter(word[i][r] for i in members)


def step_cost(quota, current):
    assert sum(quota.values()) == sum(current.values())
    return sum((current - quota).values())


def lower_cost(which, layers, quota, locked):
    """Relax global sizes. Enumerate single-round maps in these strata, then
    the cheapest unions of coverage masks attainable with ANY number of rounds.
    Each useful step sets at least one new bit, so going up in mask order is exact.
    """
    nodes = sorted(i for k in which for i in layers[k])
    required = sorted(set(combinations(nodes, 2)).intersection(locked))
    step = {}
    for labels in product(FOLDS, repeat=len(nodes)):
        words = dict(zip(nodes, labels))
        score = sum(step_cost(quota[k], Counter(words[i] for i in layers[k]))
                    for k in which)
        mask = sum(1 << t for t, (i, j) in enumerate(required) if words[i] == words[j])
        step[mask] = min(score, step.get(mask, score))
    value = [float("inf")] * (1 << len(required))
    value[0] = 0
    for u in range(len(value)):
        for mask, fee in step.items():
            v = u | mask
            value[v] = min(value[v], value[u] + fee)
    print("Lower bound for strata", which, "pairs", required, "cost", value[-1])
    return value[-1], set(required)


def two_round_obstruction(rows, missing, layers, quota):
    """If both endpoints lie in different first-round folds then their missing
    edge must meet in round two. Test only such edges crossing a particular fold.
    Any connected component must lie in one fold of the second round.
    """
    assert rows == list(range(430, 442)) == layers[28]
    assert [quota[28][d] for d in FOLDS] == [4, 4, 4]
    edges = set(combinations(rows, 2)).intersection(missing)
    assert len(edges) == 27
    worst = Counter()
    for others in combinations([r for r in rows if r != 436], 3):
        fold = {436, *others}
        adj = defaultdict(set)
        for i, j in edges:
            if (i in fold) != (j in fold):
                adj[i].add(j)
                adj[j].add(i)
        remain = set(rows)
        largest = 0
        while remain:
            seen = {remain.pop()}
            search = list(seen)
            while search:
                for j in adj[search.pop()]:
                    if j not in seen:
                        search.append(j)
                        seen.add(j)
            remain.difference_update(seen)
            largest = max(largest, len(seen))
        worst[largest] += 1
    assert sum(worst.values()) == comb(11, 3) and min(worst) > 4
    print("Group 31: largest forced component over 165 choices", dict(sorted(worst.items())))
    # A smaller obstruction on a subset of the missing edges.
    star = {i for i in rows if tuple(sorted((i, 436))) in edges}
    assert star == {430, 431, 433, 437, 438, 441}
    assert {(430, 438), (437, 438)} <= edges
    assert {tuple(sorted((i, j))) for i in [430, 437] for j in [434, 435, 439]} <= edges


def covered_at(word, pair):
    u, v = pair
    return {t for t in FOLDS if word[u][t] == word[v][t]}


def main():
    raw = read("source/strata.csv", "row stratum a b c",
               "91a487bb7085f1172e10a2332ecafee5dbf7f24bd97f3f1eaf2228499b583d3f")
    orig = partition(raw, "abc")
    layers = defaultdict(list)
    layer = {int(d["row"]): int(d["stratum"]) for d in raw}
    for i in sorted(ROW):
        layers[layer[i]].append(i)
    assert set(layers) == set(range(38))
    quota = {k: capacity(orig, members, 0) for k, members in layers.items()}
    for k, members in layers.items():
        sizes = [quota[k][t] for t in FOLDS]
        assert max(sizes) - min(sizes) <= 1
        for t in FOLDS:
            assert capacity(orig, members, t) == quota[k]
    refs = read("source/papers.csv", "row doi method n_ids",
                "bbcf5668bda77969bdd69809998a595eb3a15c93eac5c07edfb146f10f03172b")
    blocks = defaultdict(list)
    linked = {int(d["row"]) for d in refs}
    assert len(linked) == len(refs) == 403 and linked <= ROW
    for d in sorted(refs, key=lambda d: int(d["row"])):
        blocks[d["doi"], d["method"]].append(int(d["row"]))
    groups = [v for v in blocks.values() if len(v) >= 2]
    assert len(groups) == 47 and len(blocks) == 59
    census = [set(combinations(g, 2)) for g in groups]
    pairs = set.union(*census)
    missing = {p for p in pairs if not covered_at(orig, p)}
    assert (len(pairs), len(missing)) == (2564, 853)

    def can_meet(i, j):
        counts = Counter([layer[i], layer[j]])
        return any(all(quota[k][t] >= n for k, n in counts.items()) for t in FOLDS)
    locked = {p for p in missing if not can_meet(*p)}
    assert (len(locked), len(missing - locked)) == (8, 845)
    print("Initially covered, missing, feasible, impossible:", len(pairs - missing),
          len(missing), len(missing - locked), len(locked))
    print("Impossible pairs:", sorted(locked))
    balanced_impossible = {p for p in missing
                           if layer[p[0]] == layer[p[1]] and len(layers[layer[p[0]]]) <= 3}
    assert len(balanced_impossible) == 6 and balanced_impossible <= locked
    print("Still impossible with balanced sizes:", sorted(balanced_impossible))
    cost_parts = [(31,), (32,), (34, 35), (36,)]
    assert len(set().union(*cost_parts)) == sum(map(len, cost_parts))
    bounds = [lower_cost(g, layers, quota, locked) for g in cost_parts]
    assert [u for u, _ in bounds] == [1, 2, 2, 1]
    assert set.union(*(s for _, s in bounds)) == locked
    assert sum(u for u, _ in bounds) == 6
    assert 28 not in set().union(*cost_parts)
    two_round_obstruction(groups[30], missing, layers, quota)

    fixed, complete = (partition(read(f, "row s1 s2 s3"), ["s1", "s2", "s3"])
                       for f in ["fixed.csv", "complete.csv"])
    delta = {(i, layer[i], t + 1, fixed[i][t], complete[i][t]) for i in ROW
             for t in FOLDS if fixed[i][t] != complete[i][t]}
    moves = read("moves.csv", "row stratum round before after")
    assert len(moves) == len(delta) == 6 and all(r[2] == 3 for r in delta)
    assert {tuple(map(int, d.values())) for d in moves} == delta
    progress = []
    for name, plan, expected in (("fixed", fixed, (366, 632, 845)),
                                ("complete", complete, (366, 632, 853))):
        costs = Counter()
        for k, members in layers.items():
            for t in FOLDS:
                cost = step_cost(quota[k], capacity(plan, members, t))
                if cost:
                    costs[k, t+1] = cost
        if plan is fixed:
            assert not costs
        else:
            assert sum(costs.values()) == 6
            for which, (lower, _) in zip(cost_parts, bounds):
                assert sum(c for (g, t), c in costs.items() if g in which) == lower
        print(name, "quota costs by (stratum, round):", dict(sorted(costs.items())))
        hits = {p: covered_at(plan, p) for p in missing}
        assert {p for p, t in hits.items() if not t} == (locked if plan is fixed else set())
        cumulative = tuple(sum(any(t <= r for t in ts) for ts in hits.values()) for r in FOLDS)
        assert cumulative == expected
        separate = tuple(sum(t in ts for ts in hits.values()) for t in FOLDS)
        print(name, "round hits", separate, "cumulative repairs", cumulative,
              "old missing by hit multiplicity", dict(sorted(Counter(map(len, hits.values())).items())))
        pp = []
        for group in census:
            initial = len(group - missing)
            count = [initial + sum(any(t <= r for t in hits[p]) for p in group & missing) for r in FOLDS]
            goal = len(group - locked) if plan is fixed else len(group)
            assert initial <= count[0] <= count[1] <= count[2] == goal
            pp.append([initial] + count)
        assert [sum(x[r+1] - x[0] for x in pp) for r in FOLDS] == list(cumulative)
        progress.append(pp)
    print("group pairs old after1 after2 fixed3 complete3")
    for i, (grp, a, b) in enumerate(zip(census, *progress), 1):
        assert a[:3] == b[:3] and a[3] <= b[3]
        print(i, len(grp), *a, b[3])
    print("All independent checks passed.")


if __name__ == "__main__":
    main()
