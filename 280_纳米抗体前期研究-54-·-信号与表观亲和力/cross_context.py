"""Independent aggregate audit. Run from the project root. No files written."""
from pathlib import Path
import csv
import hashlib
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb,ceil


def read(fn):
    with open(fn,encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def select(rows,mode):
    vals=[]
    for r in rows:
        h,k=r['standard'],r['footnote']
        if mode=='standard_only' and k:continue
        if mode in ('standard','standard_only'): v=h
        elif mode=='merged': v=h or k
        elif mode=='merged_alt': v=k or h
        else: raise ValueError('Unexpected definition')
        if v:
            vals.append((-F(v), F(r['signal1']),
                         None if r['signal2']=='nd' else F(r['signal2'])))
    assert len({z[0] for z in vals})==len(vals)
    return tuple((x,y) for _,x,y in sorted(vals))


def incidence(x):
    """Score one list against its input order. Double scores for exact ties."""
    t=[0]*len(x)
    for j,b in enumerate(x):
        for i in range(j):
            v=int(x[i]<b)+int(x[i]<=b)
            t[j]+=v
            t[i]+=v
    return sum(t)//2,t


@lru_cache(None)
def subsets(x,m):
    """Grow selected subsets by appending the next reference position."""
    n=len(x)
    hist=Counter()
    lt=[sum(1<<i for i,a in enumerate(x) if a<b) for b in x]
    le=[sum(1<<i for i,a in enumerate(x) if a<=b) for b in x]
    def visit(start,left,chosen,score):
        if not left:
            hist[score]+=1
            return
        for j in range(start,n+1-left):
            step=(lt[j]&chosen).bit_count()+(le[j]&chosen).bit_count()
            visit(j+1,left-1,chosen|1<<j,score+step)
    visit(0,m,0,0)
    # Check mass, first and second raw moments via pair inclusion counts.
    S,t=incidence(x)
    sq=sum((int(x[i]<x[j])+int(x[i]<=x[j]))**2 for j in range(n) for i in range(j))
    shared=sum(y*y for y in t)-2*sq
    disjoint=S*S-sq-shared
    assert sum(hist.values())==comb(n,m)
    assert sum(k*v for k,v in hist.items())==S*comb(n-2,m-2)
    assert sum(k*k*v for k,v in hist.items())==(
        sq*comb(n-2,m-2)+shared*comb(n-3,m-3)+disjoint*comb(n-4,m-4))
    return hist


@lru_cache(None)
def extremes(n,known):
    """Visit every subset of missing positions without guessing its best order.

    Along with a prefix of the known second-variable chain keep the subset
    of missing items used so far. Last may be the final prefix item or any
    member of that subset. Its gain counts all preceding items with a lower
    reference index. New ties cannot widen the range because the mean score
    across all strict refinements of such ties equals the tied score.
    """
    U=[i for i in range(n) if i not in known]
    size=1<<len(U)
    low=high=None
    for k in range(len(known)+1):
        oldlo,oldhi=low,high
        low=[comb(n,2)+1]*size
        high=[-1]*size
        gain=[sum(t<i for t in known[:k]) for i in U]
        if k:
            item=known[k-1]
            prior=sum(t<item for t in known[:k-1])
            mask=sum(1<<j for j,t in enumerate(U) if t<item)
        else:
            low[0]=high[0]=0
        for S in range(size):
            if k:
                bonus=prior+(mask&S).bit_count()
                a=oldlo[S]+bonus
                b=oldhi[S]+bonus
            else:
                a,b=low[S],high[S]
            choices=S
            while choices:
                bit=choices&-choices
                i=bit.bit_length()-1
                before=S^bit
                step=gain[i]+(S&(bit-1)).bit_count()
                p=low[before]+step
                q=high[before]+step
                if p<a:a=p
                if q>b:b=q
                choices^=bit
            low[S],high[S]=a,b
    return low[-1],high[-1]


def check(rows,ref):
    mode=ref['method']
    z=select(rows,mode)
    n=len(z)
    first=tuple(x for x,y in z)
    have=[(x,y) for x,y in z if y is not None]
    m=len(have)
    assert len(set(y for x,y in have))==m
    whole=incidence(first)[0]
    s1,a=incidence([x for x,y in have])
    s2,b=incidence([y for x,y in have])
    removed=Counter(s1-s2-x+y for x,y in zip(a,b))
    assert sum(k*v for k,v in removed.items())==(m-2)*(s1-s2)
    sub=subsets(first,m)
    known=tuple(i for y,i in sorted((y,i) for i,(_,y) in enumerate(z) if y is not None))
    left,right=extremes(n,known)
    target=[z[i][0] for i in known]
    gain=incidence(target)[0]
    ties=sum(comb(v,2) for v in Counter(target).values())
    yes=(gain-ties)//2
    no=comb(m,2)-yes-ties
    result={
        'groups':n,'common':m,'full_pairs':comb(n,2),'matched_pairs':comb(m,2),
        'full_first':F(whole,2),'matched_first':F(s1,2),'matched_second':F(s2,2),
        'subsets':sum(sub.values()),'le_first':sum(v for k,v in sub.items() if k<=s1),
        'le_second':sum(v for k,v in sub.items() if k<=s2),
        'min_subset':F(min(sub),2),'max_subset':F(max(sub),2),
        'second_min':left,'second_max':right,'need_to_match':ceil(F(whole-s2,2)),
        'missing_pairs':comb(n,2)-comb(m,2),
        'min_drop_delta':F(min(removed),2),'max_drop_delta':F(max(removed),2),
        'signal_agree':yes,'signal_reverse':no,'signal_tie':ties,
        'signal_score':F(gain,2*comb(m,2))}
    for k,v in result.items():
        assert F(ref[k])==v,(mode,k,ref[k],v)
    h={F(k,2):v for k,v in sorted(sub.items())}
    d={F(k,2):v for k,v in sorted(removed.items())}
    print(mode,'all checks passed','range',left,right,'bins',len(h),
          'drop frequencies',{str(k):v for k,v in d.items()})
    return h,d


def verify():
    rows=read('source/signal.csv')
    checked={r['method']:check(rows,r) for r in read('context.csv')}
    assert len(checked)==4
    for col,name in enumerate(['subsets','jackknife']):
        data=''.join(f'{k},{x},{v}\n' for k,t in checked.items() for x,v in t[col].items())
        assert data==''.join(Path(name+'.csv').read_text(encoding='utf8').splitlines(keepends=True)[1:])
        print(name,'SHA256 of data lines only, UTF-8 LF',hashlib.sha256(data.encode()).hexdigest())
    return checked


if __name__=='__main__':
    verify()
