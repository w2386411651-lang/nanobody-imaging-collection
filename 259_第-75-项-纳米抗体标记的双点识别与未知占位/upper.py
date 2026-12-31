"""Largest tipping budget over physically constrained sector alignments.

The most damaging choice of <= k sectors at fixed alignment phi erases
G(k,phi) = min_{t>=0} [k*t + sum_i (d_i(phi)-t)_+].
Choosing the *hardest* alignment and t are both minima. Interchange them.
For a fixed t the best alignment separates over independent rings or pores.
For any alignment a minimizing threshold is 0 or one of its positive d_i.
Thus enumerating the union of those knots suffices. All scores use integers
on a common exact denominator until the tables are written.
"""
from analysis import Counter, F, lcm, write
from transfer import data
from itertools import accumulate

def differences(x, y, sign, shift):
    return tuple(y[8*(j//8)+(sign*j+shift)%8]-v for j,v in enumerate(x))

def leg(z,t):
    return sum(a-t for a in z if a>t)

def main():
    records=list(data())
    out=[]; witness=[]
    for j,kind in enumerate(('raw','equalized')):
        unit=lcm(*(p.denominator for _,_,w in records for row in w[j] for p in row))
        points=[(a,b,*[tuple(int(p*unit)for p in row)for row in w[j]]) for a,b,w in records]
        D=sum(sum(y)-sum(x) for a,b,x,y in points)
        assert D>0
        for mode in ['cyclic','coupled','dihedral','global']:
            # Each block has its own transform, except for the global check.
            blocks=[]
            for a,b,x,y in points:
                for begin,end,rg in ([(0,16,'both')] if mode=='coupled'
                                     else [(0,8,'CR'),(8,16,'NR')]):
                    options=[(s,h,differences(x[begin:end],y[begin:end],s,h))
                             for s in ([1,-1]if mode=='dihedral'else [1])for h in range(8)]
                    blocks.append(((a,b,rg),options))
            if mode!='global':
                # Remove duplicate options and duplicate blocks for the search only.
                hist=Counter(tuple(sorted(set(tuple(sorted(v for v in z if v>0))
                                 for s,h,z in options))) for key,options in blocks)
                knots={0}|{v for choices in hist for z in choices for v in z}
                penalty={t:sum(n*min(leg(z,t)for z in opts)for opts,n in hist.items())
                         for t in sorted(knots)}
                def lower(k):
                    return min((k*t+v,t)for t,v in penalty.items())
            else:
                # One and the same cyclic shift for all 1884 rings.
                totals=[]
                for h in range(8):
                    vals=sorted((max(0,v) for key,opts in blocks for v in opts[h][2]),reverse=True)
                    totals.append([0]+list(accumulate(vals)))
                def lower(k):
                    return min((row[k],h)for h,row in enumerate(totals))
            for m,measure in [(1,'compatible'),(2,'symmetric')]:
                def first(strict):
                    # Smallest k for which every permitted alignment admits an erasure.
                    left,right=0,len(points)*16
                    while left<right:
                        mid=(left+right)//2
                        if m*lower(mid)[0]>=D+strict:right=mid
                        else:left=mid+1
                    assert m*lower(left)[0]>=D+strict
                    return left
                k=first(0); strict=first(1)
                v0,t0=lower(k-1);v1,t1=lower(k)
                assert m*v0<D<=m*v1
                # An alignment attaining min G(k-1) realizes the largest tipping count.
                # It need not attain min G(k) in general, so verify the two separately.
                selected=[]
                for key,opts in blocks:
                    s,h,z=opts[t0] if mode=='global' else min(opts,key=lambda e:leg(e[2],t0))
                    selected.append((key,s,h,z))
                loss=sorted([(v,key,i)for key,s,h,z in selected for i,v in enumerate(z)if v>0],
                            reverse=True)
                assert sum(sum(z)for key,s,h,z in selected)==D and len(loss)>=k
                assert sum(v for v,key,i in loss[:k-1])==v0
                erased=sum(v for v,key,i in loss[:k])
                assert erased>=v1
                ranks={(key,i):r for r,(v,key,i)in enumerate(loss[:k],1)}
                for key,s,h,z in selected:
                    a,b,rg=key
                    for off,r in ([(0,'CR'),(8,'NR')] if rg=='both'else [(0,rg)]):
                        witness.append([kind,mode,measure,a,b,r,s,h,
                                        *[ranks.get((key,off+i),0)for i in range(8)]])
                shifts=[]
                if mode=='global':
                    shifts=[next(i for i,v in enumerate(row)if m*v>=D)for row in totals]
                    assert max(shifts)==k
                cut=lambda t: str(F(t,unit)) if mode!='global' else ''
                out.append([kind,mode,measure,D/unit,k,strict,(D-m*v0)/unit,(D-m*v1)/unit,
                            (D-m*erased)/unit,cut(t0),cut(t1),len(penalty)if mode!='global'else '',
                            ' '.join(map(str,shifts))])
    write('ceiling','type orientation measure gain_total max_first_zero_or_below max_first_below '
          'before after witness_after cutoff_before cutoff_after knots by_global_shift',out)
    write('alignment_witness','type orientation measure GA G5M ring sign shift '
          'rank1 rank2 rank3 rank4 rank5 rank6 rank7 rank8',witness)

if __name__=='__main__':main()
