"""Exact per-paper aliases for 12 train/test counts. Standard library only.

Use 'python -B aggregate.py' to verify all three CSVs with the standard library.
--generate rebuilds per-paper tables. Add --search-global to also rerun the
optional SciPy search for a joint permutation. Without --generate this flag
only tests whether a new witness can be found; witnesses are not unique.
Per-paper donor sets may overlap across papers. The separate global table
uses each row exactly once. All donors come from outside the target's source.
"""
import sys
from collections import Counter
from functools import lru_cache
from membership import F, I, Q, link, out, read, src


def marginal(v):
    return tuple(sum(F[j][t] == a for j in v)
                 for t in range(3) for a in range(3))


def find(target, donors, cap):
    """Search row sets matching the three old margins in the required new fold."""
    rows = {}
    for j in donors:
        rows.setdefault(src[j], {}).setdefault(F[j], []).append(j)
    avail = tuple(sorted(rows, key=lambda g: (len(rows[g]), g)))

    def pos(f):
        return f[0], f[1]+3, f[2]+6

    @lru_cache(None)
    def solve(u, used, previous, b):
        n = sum(b[:3])
        if n == 0:
            return ()
        if (len(avail) - u) * cap - used < n:
            return None
        g = avail[u]
        cand = [j for f, ids in rows[g].items()
                if all(b[a] for a in pos(f)) for j in ids if previous < j]

        def ordering(j):
            return -sum(b[a] for a in pos(F[j])), j

        seen = set()
        for j in sorted(cand, key=ordering):
            if F[j] in seen:
                continue
            # Within one group and a fixed code the smallest allowed row
            # leaves every continuation available to any larger row.
            seen.add(F[j])
            z = list(b)
            for a in pos(F[j]):
                z[a] -= 1
            if used+1 == cap:
                tail = solve(u+1, 0, 0, tuple(z))
            else:
                tail = solve(u, used+1, j, tuple(z))
            if tail is not None:
                return (j,) + tail
        return solve(u+1, 0, 0, b)

    return solve(0, 0, 0, marginal(target))


def counts(v, train):
    # Independent set-difference check of all 12 cells.
    tests = [{j for j in I if F[j][t] == a} for t in range(3) for a in range(3)]
    tests.extend({j for j in I if link[j] == a} for a in range(3))
    return tuple(len(set(v)-s if train else set(v)&s) for s in tests)


def find_global(f):
    """Find a joint witness for one new fold. Optional search needs SciPy."""
    from collections import defaultdict
    import numpy as np
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import coo_matrix

    # A target slot is indexed by its DOI memberships. Each of the two
    # multi-membership rows thus receives a single common donor.
    targets = {i: tuple(k for k, v in Q.items() if i in v)
               for i in I if link[i] == f}
    capacities = Counter(targets.values())
    group = {p: src[min(Q[p[0]])] for p in capacities}
    edges = [(p, j) for p in capacities for j in targets if src[j] != group[p]]
    mat = defaultdict(list)
    for t, (p, j) in enumerate(edges):
        mat['row', j].append(t)
        mat['slot', p].append(t)
        mat['max', group[p], src[j]].append(t)
        for k in p:
            for u, a in enumerate(F[j]):
                if a != 2:  # the third count is determined by the total
                    mat['fold', k, u, a].append(t)
    lo, hi, r, s = [], [], [], []
    for key, ix in mat.items():
        typ = key[0]
        if typ == 'row':
            v = 1
        elif typ == 'slot':
            v = capacities[key[1]]
        elif typ == 'max':
            v = 3
        else:
            v = sum(F[j][key[2]] == key[3] for j in Q[key[1]])
        r.extend([len(lo)] * len(ix))
        s.extend(ix)
        lo.append(0 if typ == 'max' else v)
        hi.append(v)
    A = coo_matrix((np.ones(len(r)), (r, s)),
                   shape=(len(lo), len(edges))).tocsr()
    z = milp(np.zeros(len(edges)), integrality=np.ones(len(edges)),
             bounds=Bounds(0, 1), constraints=LinearConstraint(A, lo, hi),
             options={'time_limit': 45})
    if z.x is None:
        raise RuntimeError(z.message)
    perm = {}
    for (p, j), x in zip(edges, z.x):
        if x > 0.5:
            perm[next(i for i, q in targets.items() if q == p and i not in perm)] = j
    return perm


def verify_global(perm):
    assert sorted(perm) == sorted(perm.values()) == I
    assert all(src[i] != src[j] and link[i] == link[j] for i, j in perm.items())
    repeats = Counter((src[i], src[j]) for i, j in perm.items())
    assert max(repeats.values()) == 3
    for target in Q.values():
        other = {perm[i] for i in target}
        assert len(other) == len(target)
        for train in [False, True]:
            assert counts(target, train) == counts(other, train)
    # A pigeonhole argument suffices for global optimality of the maximum
    # number sent between an ordered pair of distinct source components.
    assert len(Q[32]) == 32
    assert len({src[i] for i in I if link[i] == link[min(Q[32])]}) - 1 == 13
    assert 2 * 13 < 32 <= 3 * 13
    print("Global permutation: 405 rows, 58 papers, 12 matched counts, max load 3.")
    print("Rows with different old fold triples:", sum(F[i] != F[perm[i]] for i in I))


def global_witness():
    if '--search-global' in sys.argv:
        perm = {i: j for f in range(3) for i, j in find_global(f).items()}
    else:
        perm = {int(r['row']): int(r['donor']) for r in read('aggregate_global')}
    verify_global(perm)
    if '--search-global' in sys.argv and '--generate' not in sys.argv:
        return
    out('aggregate_global',
        'row donor source donor_source a b c donor_a donor_b donor_c new_fold',
        [(i, perm[i], src[i], src[perm[i]], *F[i], *F[perm[i]], link[i]) for i in I])


def main():
    summary, witness = [], []
    for k, target in Q.items():
        i = min(target)
        assert all(link[j] == link[i] and src[j] == src[i] for j in target)
        donors = [j for j in I if src[j] != src[i] and link[j] == link[i]]
        m = len({src[j] for j in donors})
        n = len(target)
        # All target rows share one new fold. A set with identical margins
        # must also be entirely in that fold. The m available other sources
        # therefore force some source to supply at least ceil(n/m) rows.
        cap = (n+m-1)//m
        sol = find(target, donors, cap)
        assert sol is not None and len(set(sol)) == len(sol) == n
        assert set(sol) <= set(donors)
        load = Counter(src[j] for j in sol)
        assert max(load.values()) == cap
        assert counts(target, False) == counts(sol, False)
        assert counts(target, True) == counts(sol, True)
        summary.append([k, src[i], link[i], n, m, cap, len(load),
                        int(cap == 1), *counts(target, True)])
        for j in sorted(sol):
            witness.append([k, j, src[j], *F[j], link[j]])
    assert len(summary) == 58 and len(witness) == 407
    hist = Counter(r[5] for r in summary)
    assert hist == {1: 52, 2: 5, 3: 1}
    out("aggregate_summary",
        "paper source new_fold rows available_sources min_max_load used_sources distinct_possible "
        "train_a0 train_a1 train_a2 train_b0 train_b1 train_b2 train_c0 train_c1 train_c2 "
        "train_new0 train_new1 train_new2", summary)
    out("aggregate_donors", "paper donor donor_source a b c new_fold", witness)
    print("58/58 exact aliases over all 12 folds. Minimum caps:", dict(hist))
    print("Cases needing repeats (paper, n, m, cap):",
          [(r[0], r[3], r[4], r[5]) for r in summary if r[5] > 1])


if __name__ == "__main__":
    main()
    global_witness()

