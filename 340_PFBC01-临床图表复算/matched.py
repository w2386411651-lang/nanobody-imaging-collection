"""Worst matched marrow concordance gap when equal marrow histograms are required."""
from collections import Counter
from itertools import combinations
from functools import lru_cache
from math import comb
from ranks import score,require

def patterns(c,d):
    """All removal histograms summing to d."""
    if sum(c)<d:return
    if not d:
        yield (0,)*len(c)
        return
    for n in range(min(d,c[0])+1):
        for rest in patterns(c[1:],d-n):
            yield (n,)+rest

class Graph:
    # Edge means a discordance (PFBC01) or a concordance (FDG).
    def __init__(self,rows,groups,good):
        self.levels=tuple(tuple(i for i,(_,p) in enumerate(rows) if p==y)for y in groups)
        self.counts=tuple(map(len,self.levels))
        self.links=tuple(sum(1<<j for j,(u,v) in enumerate(rows) if (x-u)*(y-v)*good>0)for x,y in rows)
        self.deg=tuple(v.bit_count()for v in self.links)
        self.total=sum(self.deg)//2
        self.masks=tuple(sum(1<<i for i in row) for row in self.levels)
        self.values=tuple(tuple(sorted(self.deg[k] for k in t))for t in self.levels)

    def lower(self,d):
        # Sum of degrees double counts edges between removed points.
        # There are no edges inside each reference stratum.
        return max(0,sum(sum(x[:n])+comb(n,2) for n,x in zip(d,self.values) if n)-comb(sum(d),2))

    def minimum(self,d,cap):
        """Minimum edge loss by deletion, truncated at cap if no improvement."""
        if cap<=0:return cap
        fixed=sum(m for m,n,s in zip(self.masks,d,self.counts)if s==n)
        fixed_loss=sum(self.deg[i] for i in range(len(self.deg)) if fixed>>i&1)
        fixed_loss-=sum((e&fixed).bit_count()for i,e in enumerate(self.links) if fixed>>i&1)//2
        if fixed_loss>=cap:return cap
        blocks=[]
        for ids,n in zip(self.levels,d):
            if 0<n<len(ids):
                opts=[]
                for ix in combinations(ids,n):
                    mask=sum(1<<i for i in ix)
                    loss=sum(self.deg[i]-(self.links[i]&fixed).bit_count() for i in ix)
                    opts.append((loss,mask,ix))
                blocks.append((n,sorted(opts)))
        blocks.sort(key=lambda item:(len(item[1]),-item[0]))
        best=cap
        def rec(k,removed,loss):
            nonlocal best
            if loss>=best:return
            if k==len(blocks):
                best=loss
                return
            lb=loss
            r=0
            for j in range(k,len(blocks)):
                n,opts=blocks[j]
                def extra(x):return x[0]-sum((self.links[i]&removed).bit_count() for i in x[2])
                lb+=min(map(extra,opts))-r*n
                r+=n
            if lb>=best:return
            for add,m,ix in blocks[k][1]:
                inc=add-sum((self.links[i]&removed).bit_count()for i in ix)
                rec(k+1,removed|m,loss+inc)
        rec(0,0,fixed_loss)
        return best

def joint(a,b,k):
    groups=sorted(set(y for x,y in list(a)+list(b)))
    p,f=Graph(a,groups,-1),Graph(b,groups,1)
    require(all(m>=n for m,n in zip(p.counts,f.counts)),'Reference inclusion')
    best=comb(k,2)+1
    seen=0
    checked=0
    proof=[]
    for df in patterns(f.counts,len(b)-k):
        seen+=1
        kept=tuple(m-r for m,r in zip(f.counts,df))
        dp=tuple(m-r for m,r in zip(p.counts,kept))
        comparable=comb(k,2)-sum(comb(x,2)for x in kept)
        base=comparable-p.total-f.total
        lf=f.lower(df)
        lp=p.lower(dp)
        if base+lp+lf>=best:continue
        checked+=1
        cf=f.minimum(df,best-base-lp)
        if base+lp+cf>=best:continue
        cp=p.minimum(dp,best-base-cf)
        if base+cf+cp<best:
            best=base+cf+cp
            proof=[comparable-(p.total-cp),f.total-cf,comparable]
    require(proof[0]-proof[1]==best,'Gap')
    return dict(n=k,histograms=seen,refined=checked,worst_gap_pairs=best,
        example_counts_p_f_pairs=proof)

def joined(a,b):
    out=[]
    for k in range(len(b),30,-1):
        row=joint(a,b,k)
        out.append(row)
        if row['worst_gap_pairs']<=0:break
    return out
