"""Independent audit for Zhou et al., DOI 10.1007/s00259-025-07115-3.

Usage: python -B check_strata.py [inputs/Zhou2025.pdf]
Requires pypdf, Pillow and numpy. No internet, patient linkage or file writes.
The units internally are HALF a concordant MPR/non-MPR pair.
"""
import argparse
import hashlib
import io
import json
import re
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path

import numpy as np
from pypdf import PdfReader


def need(a, name):
    if not a:
        raise ValueError(name)


def source(path):
    raw=path.read_bytes()
    need(hashlib.sha256(raw).hexdigest()=='514bf4088ba7cc8c32fb52753e0f3a1dd3d5951c9e977bd177e3401204ed64c6',
         'Input is not the audited version of supplementary material')
    pages=PdfReader(io.BytesIO(raw)).pages
    table=' '.join(pages[0].extract_text().split())
    need('Negative Low-positive High-positive Total' in table,'Table labels')
    rows=[]
    for label in ('Non-MPR','MPR','Total'):
        hit=re.search(r'\b'+label+r'\s+(\d+) (\d+) (\d+) (\d+)\b' if label!='MPR'
                      else r'(?<!-)\bMPR\s+(\d+) (\d+) (\d+) (\d+)\b',table)
        vals=tuple(map(int,hit.groups()))
        need(sum(vals[:3])==vals[3],label)
        rows.append(vals[:3])
    neg,pos,tot=rows
    need(tuple(i+j for i,j in zip(neg,pos))==tot,'Table column sums')
    need('Supplementary Figure 3' in pages[3].extract_text(),'Figure identity')
    pix=np.asarray(pages[3].images[0].image.convert('RGB'),dtype=int)
    need(pix.shape==(781,1325,3),'Unexpected figure dimensions')
    red,green,blue=pix.transpose(2,0,1)

    def read(mask):
        # Cross every bar in the same horizontal section, above the axis
        # and below the shortest bar. Exclude the legend from the scan.
        idx=np.flatnonzero(mask[700])
        bands=np.split(idx,np.flatnonzero(np.diff(idx)>1)+1)
        tips=[]
        for band in bands:
            if len(band)<6:
                continue
            col=round(np.mean(band))
            tip=int(np.flatnonzero(mask[100:734,col])[0])+100
            need(np.mean(mask[tip:721,col])>.98,'Non-contiguous bar')
            tips.append(-tip) # high bars have smaller pixel ordinates
        return Counter(tips)

    nr=read((red>180)&(red-blue>95)&(red-green>65))
    pr=read((blue-red>65)&(blue>130)&(green<170))
    need(sum(nr.values())==sum(neg)==14 and sum(pr.values())==sum(pos)==27,'Bar counts')
    levels=sorted(set(nr)|set(pr))
    need(min(y-x for x,y in zip(levels,levels[1:]))>8,'Different levels may overlap at 4 px')
    return pos,neg,[(pr[k],nr[k]) for k in levels]


def tissue(pos,neg):
    # Number of fully concordant outside-bin pairs, number inside each bin.
    return sum(x*sum(neg[:j]) for j,x in enumerate(pos)),tuple(x*y for x,y in zip(pos,neg))


@lru_cache(None)
def split_count(size):
    # All compositions of this outcome count across 3 pathology categories.
    options=[]
    for i in range(size+1):
        for j in range(size-i+1):
            v=(i,j,size-i-j)
            options.append((v,factorial(size)//prod(map(factorial,v))))
    return options


def solve(pos,neg,hist):
    # At each bar level store the numbers assigned to the 3 bins by outcome.
    # Future contributions depend on the past only through these 6 counts.
    # Each component holds one possibly different optimizer's best score.
    coeffs=(0,1,2)
    target=pos+neg
    zero=(0,)*12
    states={(0,)*6:(1,zero,zero)}
    for rp,rn in hist:
        nxt={}
        for (a,ka),(b,kb) in product(split_count(rp),split_count(rn)):
            step=a+b
            for old,(num,lo,hi) in states.items():
                key=tuple(x+y for x,y in zip(old,step))
                if any(x>cap for x,cap in zip(key,target)):
                    continue
                # Contributions from lower non-MPR bars plus those at this level.
                gain=[]
                for tie in coeffs:
                    d=tuple(a[i]*(2*old[i+3]+tie*b[i]) for i in range(3))
                    gain.extend((*d,sum(d)))
                small=tuple(x+y for x,y in zip(lo,gain))
                large=tuple(x+y for x,y in zip(hi,gain))
                mass=num*ka*kb
                if key in nxt:
                    mult,low,high=nxt[key]
                    mass+=mult
                    small=tuple(map(min,small,low))
                    large=tuple(map(max,large,high))
                nxt[key]=(mass,small,large)
        states=nxt
    need(len(states)==1,'Infeasible outcome totals')
    mass,low,high=states[target]
    expected=prod(factorial(sum(v))//prod(map(factorial,v)) for v in (pos,neg))
    need(mass==expected,'Missing assignments')
    return mass,tuple(zip(low,high))


def delete_one(pos,neg,hist,tie):
    # For each fixed outcome and score level a deleted bar can be assigned
    # to any nonempty category of that outcome. All other pairings are free.
    ans={}
    mat=[[x*y*(2 if i>j else tie if i==j else 0) for j,(_,y) in enumerate(hist)]
         for i,(x,_) in enumerate(hist)]
    base=sum(map(sum,mat))
    for axis,counts,label in [(0,pos,'MPR'),(1,neg,'non_MPR')]:
        slices=mat if axis==0 else list(zip(*mat))
        possible=[]
        for q,block in zip(hist,slices):
            if q[axis]==0:
                continue
            cost,rem=divmod(sum(block),q[axis])
            need(rem==0,'Equal-height deletion accounting')
            for k,n in enumerate(counts):
                if n:
                    p,m=list(pos),list(neg)
                    (p if axis==0 else m)[k]-=1
                    fixed,inside=tissue(p,m)
                    num=base-cost-2*(fixed+sum(inside))
                    den=2*sum(p)*sum(m)
                    possible.append(Q(num,den))
        ans[label]=[str(min(possible)),str(max(possible))]
    return base,ans


def pareto(values):
    # Retain only nondominated reachable triples for minimization.
    # Lexicographic order fixes dominance in coordinate 1, then a
    # prefix minimum in coordinate 2 suffices for the remaining test.
    ordered=sorted(values)
    best=[10**9]*(1+max(y for x,y,z in ordered))
    out=set()
    for x,y,z in ordered:
        if min(best[:y+1])>z:
            out.add((x,y,z))
            best[y]=z
    return out


def frontier(pos,neg,hist,tie):
    target=pos+neg
    states={(0,)*6:{(0,0,0)}}
    for rp,rn in hist:
        nxt=defaultdict(set)
        for (a,_),(b,_) in product(split_count(rp),split_count(rn)):
            step=a+b
            for old,records in states.items():
                key=tuple(x+y for x,y in zip(old,step))
                if any(x>cap for x,cap in zip(key,target)):
                    continue
                i,j,k=(a[h]*(2*old[h+3]+tie*b[h]) for h in range(3))
                nxt[key].update((x+i,y+j,z+k) for x,y,z in records)
        states={key:pareto(v) for key,v in nxt.items()}
    return states[target]


def joint_summary(records,same):
    rates=[tuple(Q(v,2*d) for v,d in zip(row,same)) for row in records]
    # Unique-stratum witnesses are preserved under dominance since no
    # attainable vector can have all three scores at or below 1/2.
    need(min(map(max,rates))>Q(1,2),'Unique-stratum witness test needs a strict bound')
    # Each order statistic may be minimized by a different assignment.
    return dict(
        min_strata_above_half=min(sum(y>Q(1,2) for y in r) for r in rates),
        minimum_of_best_auc=str(min(map(max,rates))),
        minimum_of_middle_auc=str(min(sorted(r)[1] for r in rates)),
        min_best_of_low_high=str(min(max(r[1:]) for r in rates)),
        possible_only_one_above_half=[
            any(r[g]>Q(1,2) and all(r[k]<=Q(1,2) for k in range(3) if g!=k)
                for r in rates) for g in range(3)])


def toy():
    # Check the DP against explicit assignments of two small synthetic tables.
    for pos,neg,hist in [
        ((1,2,1),(2,1,1),[(2,1),(0,1),(1,0),(1,2)]),
        ((0,1,2),(1,1,1),[(1,1),(1,2),(1,0)])]:
        mass,bounds=solve(pos,neg,hist)
        def labels(ns):
            return set(permutations([i for i,n in enumerate(ns) for _ in range(n)]))
        pp=[i for i,(x,_) in enumerate(hist) for _ in range(x)]
        nn=[i for i,(_,x) in enumerate(hist) for _ in range(x)]
        checks=[]
        deleted={(tie,label):[] for tie in range(3) for label in ('MPR','non_MPR')}
        for a,b in product(labels(pos),labels(neg)):
            v=[]
            for t in range(3):
                scores=[0,0,0]
                for (i,g),(j,h) in product(zip(pp,a),zip(nn,b)):
                    if g==h:
                        scores[g]+=2 if i>j else t if i==j else 0
                v.extend((*scores,sum(scores)))
                for label,items in [('MPR',pp),('non_MPR',nn)]:
                    for removed in range(len(items)):
                        q=0
                        size=0
                        for (ip,i),(jn,j) in product(enumerate(pp),enumerate(nn)):
                            if (ip if label=='MPR' else jn)==removed:
                                continue
                            z=2 if i>j else t if i==j else 0
                            q+=z-2*int(a[ip]>=b[jn])
                            size+=1
                        deleted[t,label].append(Q(q,2*size))
            checks.append(v)
        for tie in range(3):
            triples=set(tuple(r[4*tie:4*tie+3]) for r in checks)
            exact={x for x in triples if not any(y!=x and all(a<=b for a,b in zip(y,x)) for y in triples)}
            need(exact==frontier(pos,neg,hist,tie),'Toy joint bounds')
            _,deletion=delete_one(pos,neg,hist,tie)
            for label in deletion:
                r=deleted[tie,label]
                need(deletion[label]==[str(min(r)),str(max(r))],'Toy deletion bounds')
        need(len(checks)==mass and tuple((min(r),max(r)) for r in zip(*checks))==bounds,'Toy enumeration')


def analyze(path):
    toy()
    pos,neg,hist=source(path)
    fixed,same=tissue(pos,neg)
    n=sum(neg)*sum(pos)
    count,bounds=solve(pos,neg,hist)
    out=dict(pairs=n,distinct_bar_assignments=count,strict_cross_bin_tissue_wins=fixed,
             within_pairs=[*same,sum(same)],tissue_midrank=str(Q(2*fixed+sum(same),2)),
             tissue_upper=fixed+sum(same),modes={})
    den=(*same,sum(same))
    for t,key in enumerate(('all_equal_height_lose','midrank','all_equal_height_win')):
        v=bounds[4*t:4*t+4]
        u,deletions=delete_one(pos,neg,hist,t)
        edge=frontier(pos,neg,hist,t)
        need(min(map(sum,edge))==v[3][0],'Minimum over Pareto front')
        out['modes'][key]=dict(
            joint=joint_summary(edge,same),
            overall_U=str(Q(u,2)),
            within_U=[[str(Q(x,2)),str(Q(y,2))] for x,y in v],
            within_AUC=[[str(Q(x,2*d)),str(Q(y,2*d))] for (x,y),d in zip(v,den)],
            strictly_above_half=[x>d for (x,y),d in zip(v,den)],
            after_deletion_minus_best_tissue=deletions)
    return out


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('pdf',type=Path,nargs='?',default=Path('inputs/Zhou2025.pdf'))
    print(json.dumps(analyze(cli.parse_args().pdf),indent=2))
