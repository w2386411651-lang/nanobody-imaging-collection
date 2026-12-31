"""Exact arithmetic for ordinal contrasts on paired outcomes."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,permutations,product
from math import comb
from panels import score,payload,require

def frac(x):return str(F(x))

def bounds(z):
    z=list(z)
    return [frac(min(z)),frac(max(z))]

def summary(v):
    slots={'pooled':[],'within':[],'cross':[],'mono':[],'combo':[],
           'R_mono_N_combo':[],'R_combo_N_mono':[],'drop_only_mono_N':[]}
    for i,r in enumerate(v):
        for j,x in enumerate(r):
            m,n=i<4,j==0
            slots['pooled'].append(x)
            slots['within' if m==n else 'cross'].append(x)
            slots[('mono' if m else 'combo') if m==n else
                  ('R_mono_N_combo' if m else 'R_combo_N_mono')].append(x)
            if not n:slots['drop_only_mono_N'].append(x)
    return {k:dict(pairs=len(z),credit=frac(F(sum(z),2)),auc=frac(F(sum(z),2*len(z))))
            for k,z in slots.items()}

def difference(first,second):
    return {k:{s:frac(F(v[s])-F(second[k][s])) for s in ['credit','auc']} for k,v in first.items()}

def label_tail(group):
    # Upper tail under exchangeable labels, not a test of the AUC contrast.
    p,n=group
    items=[x for x,a in p+n]
    target=sum(map(sum,payload(group)))
    hits=0
    for c in combinations(range(13),3):
        total=sum(score(x,items[j]) for i,x in enumerate(items) if i not in c for j in c)
        hits+=total>=target
    return [hits,comb(13,3)]

def operating(group):
    p,n=group
    x=[s for s,a in p]
    y=[s for s,a in n]
    cuts=[(0,0)]+[(sum(v>=c for v in x),sum(v>=c for v in y)) for c in sorted(set(x+y),reverse=True)]
    opt=[max(t for t,f in cuts if f<=k) for k in range(len(y)+1)]
    sets=[]
    for k in range(1,13):
        cut=sorted(x+y,reverse=True)[k-1]
        above=sum(v>cut for v in x+y)
        base=sum(v>cut for v in x)
        sets.append([base+max(0,k-above-y.count(cut)),base+min(x.count(cut),k-above)])
    return dict(max_responders_at_most_fp=opt,top_k_responders=sets)

def paired_matrices(im,tps):
    # All possible orderings within each responder arm. TPS columns
    # for the two combination nonresponders coincide. No linkage is needed.
    require(all(t[1]==t[2] for t in tps),'Check TPS controls')
    def diffs(a,b):
        return tuple(tuple(i-j for i,j in zip(v,w)) for v,w in zip(a,b))
    matrices=set()
    for a,b in product(set(permutations(tps[:4])),set(permutations(tps[4:]))):
        d=diffs(im,a+b)
        matrices.add(tuple(sorted(d[:4]))+tuple(sorted(d[4:])))
    return sorted(matrices)

@lru_cache(None)
def convolution(values,draws):
    counts=Counter(values)
    out={0:1}
    for _ in range(draws):
        z=Counter()
        for a,k in out.items():
            for b,v in counts.items():z[a+b]+=k*v
        out=dict(z)
    return out

def distribution(mat):
    # Within each outcome class, resample people with replacement.
    # For a fixed ordered resample of the controls, each responder
    # contributes the integer sum against those controls.
    a,b=len(mat),len(mat[0])
    hist=Counter()
    for js in product(range(b),repeat=b):
        values=tuple(sorted(sum(v[j] for j in js)for v in mat))
        hist.update(convolution(values,a))
    require(sum(hist.values())==a**a*b**b,'Wrong resample count')
    return hist

def paired(im,tps):
    mats=paired_matrices(im,tps)
    rows=[]
    cols=[]
    hist=[]
    for m in mats:
        delta=sum(map(sum,m))
        rows.extend(F(delta-sum(row),2*9*3) for row in m)
        cols.extend(F(delta-sum(col),2*10*2) for col in zip(*m))
        h=distribution(m)
        total=sum(h.values())
        require(sum(a*b for a,b in h.items())==delta*total,'Bootstrap expectation')
        hist.append([F(sum(v for q,v in h.items() if q<=0),total),
                     F(sum(v for q,v in h.items() if q<0),total)])
    return dict(delete_any_responder=bounds(rows),delete_any_nonresponder=bounds(cols),
                distinct_rank_tables=len(mats),samples_per_table=3**3*10**10,
                p_nonpositive=bounds(a for a,b in hist),p_negative=bounds(b for a,b in hist))

def missing(tps,missed,scenarios):
    p,n=tps
    nums=[]
    # Exploratory composite outcome only: alive with documented response.
    for nr in n+missed:
        nums.append(sum(score(x[0],nr[0]) for x in p))
    total=sum(nums)
    base=[sum(map(sum,payload(block))) for block in scenarios.values()]
    return dict(complete_tps_auc=frac(F(total,100)),
                possible_image_auc=bounds([F(min(base),100),F(max(base)+40,100)]),
                possible_difference=bounds([F(min(base)-total,100),F(max(base)+40-total,100)]),
                extra_credit_to_tie=sorted([frac(F(total-b,2))for b in base]))

def analyze(tps,missed,scenarios):
    tm=payload(tps)
    baseline=summary(tm)
    out={'tps':{'counts':baseline,'label_tail':label_tail(tps),'operating':operating(tps)},
         'composite':missing(tps,missed,scenarios),'imaging':{}}
    for k,group in sorted(scenarios.items()):
        m=payload(group)
        s=summary(m)
        out['imaging'][str(k)]=dict(counts=s,delta=difference(s,baseline),
                  label_tail=label_tail(group),operating=operating(group),paired=paired(m,tm))
    return out
