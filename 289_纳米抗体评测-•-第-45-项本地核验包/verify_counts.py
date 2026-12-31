"""Independent sign-table checks for the 83-row and strict 64-row rank archives. Python standard library.

Run from any folder with python -B verify_counts.py. No score magnitudes or
molecular fields are needed. Local subset scores use a bit-mask recurrence.
Global counts use a pruned tree over papers with exact suffix extrema.
"""
from collections import Counter, defaultdict
from csv import DictReader
from functools import lru_cache
from itertools import product
from math import comb, lcm, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError('Assertions must be enabled.')

BASE = Path(__file__).resolve().parent
LIMIT = 7
LOCK = {3, 4, 5, 13, 14, 15, 22}
CELLS = tuple(a+'_'+b for a,b in product(('neg','tie','pos'), repeat=2))


def csv_rows(name):
    with (BASE / name).open(encoding='utf-8-sig', newline='') as table:
        return list(DictReader(table))


def sources(strict):
    records = csv_rows('source/ranks.csv')
    assert sorted(int(r['row']) for r in records) == list(range(1,84))
    if strict:
        flags = csv_rows('source/ordinals.csv')
        assert sorted(int(r['ordinal_in_comparison']) for r in flags) == list(range(1,84))
        fields = ('kept_in_compatible_76','name_literal','input_field_literal')
        chosen = {int(r['ordinal_in_comparison']) for r in flags if all(r[f]=='1' for f in fields)}
        assert len(chosen) == 64
        records = [r for r in records if int(r['row']) in chosen]
    groups = defaultdict(list)
    for r in records:
        groups[r['source']].append(r)
    return sorted(groups.values(), key=len)


def local_scores(group):
    """Count omissions, usable pairs and twice the two net score differences."""
    n = len(group)
    if n == 1 or not group[0]['source'].startswith('10.'):
        return Counter({(d,0,0,0):comb(n,d) for d in range(min(LIMIT,n)+1)})
    # For each vertex, represent eligible earlier partners as bit sets,
    # separating correct and incorrect partners under each prediction.
    masks = []
    for i,r in enumerate(group):
        bits = [0]*7
        for j,s in enumerate(group[:i]):
            delta = int(r['y']) - int(s['y'])
            if not delta or r['method'] != s['method']:
                continue
            bits[0] |= 1<<j
            for k,field in enumerate(('bayes','position','keyed')):
                outcome = (int(r[field])-int(s[field]))*delta
                if outcome:
                    bits[2*k+1+int(outcome<0)] |= 1<<j
        masks.append(bits)
    # Scores centered on 1/2 and doubled: positive 1, tied 0, negative -1.
    # Remove the highest set bit; remaining vertices are earlier partners.
    history = [(0,0,0)]
    counts = Counter()
    for mask in range(1<<n):
        if mask:
            i = mask.bit_length()-1
            older = mask ^ (1<<i)
            m,x,y = history[older]
            t,b1,b0,p1,p0,k1,k0 = [(u & older).bit_count() for u in masks[i]]
            history.append((m+t, x+p1-p0-b1+b0, y+k1-k0-b1+b0))
        d = n-mask.bit_count()
        if d <= LIMIT:
            counts[(d,)+history[mask]] += 1
    for d in range(min(LIMIT,n)+1):
        assert sum(v for (k,*_),v in counts.items() if k==d) == comb(n,d)
    return counts


def transform(hist, rule, restriction, scale):
    by_drop = defaultdict(Counter)
    for (d,m,p,k),count in hist.items():
        if restriction is not None and d != restriction:
            continue
        factor = scale//m if m else 0
        scores = {'papers':(factor*p,factor*k), 'pairs':(p,k), 'joint':(factor*k,k)}
        by_drop[d][scores[rule]] += count
    return [(d,x,y,n) for d,c in by_drop.items() for (x,y),n in c.items()]


def count_tree(groups, keep, size):
    # Each suffix at exactly d deletions stores its two attainable min/max
    # intervals and the number of completions, including multiplicities.
    suffix = [None]*(len(groups)+1)
    suffix[-1] = {0:(0,0,0,0,1)}
    for j in range(len(groups)-1,-1,-1):
        layer = {}
        for d,x,y,w in groups[j]:
            for rest,(a,b,c,e,total) in suffix[j+1].items():
                h = rest+d
                if h > LIMIT:
                    continue
                vals = (a+x,b+x,c+y,e+y,w*total)
                if h in layer:
                    low,high,lo,hi,n = layer[h]
                    vals = (min(low,a+x),max(high,b+x),min(lo,c+y),max(hi,e+y),n+w*total)
                layer[h] = vals
        suffix[j] = layer

    def classify(value,low,high):
        if value+low>0:
            return 2
        if value+high<0:
            return 0
        if value+low==value+high==0:
            return 1
        return None

    def query(j,d,x,y):
        a,b,c,e,total = suffix[j][d]
        i1,i2 = classify(x,a,b),classify(y,c,e)
        if i1 is not None and i2 is not None:
            result = [0]*9
            result[3*i1+i2] = total
            return result
        # Saturating a fully determined sign leaves all descendant signs
        # unchanged and means we can reuse cached subtrees.
        return descend(j,d,min(max(x,-b-1),-a+1),min(max(y,-e-1),-c+1))

    @lru_cache(maxsize=65536)
    def descend(j,d,x,y):
        result = [0]*9
        for drop,addx,addy,w in groups[j]:
            if d-drop in suffix[j+1]:
                part = query(j+1,d-drop,x+addx,y+addy)
                for i,v in enumerate(part):
                    result[i] += w*v
        return result

    answer = {n:query(0,size-n,0,0) for n in keep}
    descend.cache_clear()
    return answer


def verify(strict):
    data = sources(strict)
    size = sum(map(len,data))
    assert size == (64 if strict else 83)
    hist = [local_scores(g) for g in data]
    # At least one active paper and one usable pair for every permitted set.
    assert any(all(m>0 for d,m,p,k in h) for h in hist)
    scale = lcm(*(m for h in hist for _,m,_,_ in h if m))
    expected = {}
    tables = ('strict_joint.csv',) if strict else ('signs.csv','joint.csv')
    for table in tables:
        for r in csv_rows(table):
            n = int(r['keep'])
            key = (r.get('scope','any'),r.get('weight','joint'),n)
            assert key not in expected
            expected[key] = (int(r['count']), [int(r[c]) for c in CELLS])
    assert len(expected) == (8 if strict else 26)
    jobs = [('any','joint')] if strict else product(('any','locked'),('papers','pairs','joint'))
    for scope,rule in jobs:
        if scope=='locked' and rule=='joint':
            continue
        restrictions = [sum(int(r['row']) in LOCK for r in g) if scope=='locked' else None for g in data]
        groups = [transform(h,rule,t,scale) for h,t in zip(hist,restrictions)]
        # Inspect influential sources first. Zero-information groups can be
        # counted at suffix level without enumerating their deletions.
        groups.sort(key=lambda h:(all(x==0 and y==0 for _,x,y,_ in h), len(h)))
        keep = range(size-LIMIT,size+1) if scope=='any' else [76]
        values = count_tree(groups,keep,size)
        for n,counts in values.items():
            total = comb(size,n) if scope=='any' else prod(comb(len(g),d) for g,d in zip(data,restrictions))
            assert total == sum(counts)
            reference = expected.pop((scope,rule,n))
            assert (total,counts) == reference, (scope,rule,n,counts,reference)
        print(size,scope,rule,len(values),'rows passed',flush=True)
    assert not expected



if __name__ == '__main__':
    verify(False)
    verify(True)
    print('Verified all 34 joint sign rows from ranks and the strict roster flags.')
