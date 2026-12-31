"""Standalone verification of integer certificates for all studies and deletions."""
from analysis import *
from math import comb,prod
def certvalues(d,p):
    # Local slots u, v refer to within-paper ordinal positions before and after.
    ids=[i for i,g in enumerate(d['paper'])if g==p]
    n=len(ids);m=1<<n
    value=[0]*m
    for o in d['r']:
        rank=[[j for j,i in enumerate(t)if i in ids]for t in o]
        idx=[[ids.index(i) for i in t if i in ids]for t in o]
        y=[[d['Y'][ids[i]]for i in t]for t in idx]
        table=[[0]*n for _ in ids]
        for a,b,e in product(range(2),repeat=3):
            x=[d['v'][a][k] for k in rank[b]]
            w=6 if a==b==e else 2
            for i in range(n):
                for j in range(n):
                    actual=y[e][j if e else i]
                    table[i][j]+=w*(abs(x[i]-actual)-abs(x[j]-actual))
        # List set bits in local-rank order for every subset, using a recurrence.
        def ranked(v):
            ans=[()]*m
            for i,j in enumerate(v):
                bit=1<<j
                for mask in range(m):
                    if mask&bit:ans[mask]=ans[mask^bit]+(i,)
            return ans
        left=ranked(idx[0]);right=ranked(idx[1])
        for z in range(1,m):
            value[z]+=sum(table[i][j]for i,j in zip(left[z],right[z]))
    assert value[-1]==0
    return value
def certify(row,v):
    n=len(v).bit_length()-1;end=len(v)-1;size=int(row['min_size'])
    w=list(map(int,row['prices'].split()));scale=int(row['scale'])
    assert len(w)==n and sum(w)==int(row['total']) and scale>0
    prices=[0]*len(v);num=0
    for z in range(1,len(v)):
        bit=z&-z
        prices[z]=prices[z^bit]+w[bit.bit_length()-1]
        if z.bit_count()>=size:
            assert prices[z]>=v[z]*scale
            num+=1
    blocks=list(map(int,row['masks'].split()))
    assert len(blocks)==int(row['blocks'])
    if not blocks:
        assert size==2 and n==3 and v[end]==0
        # Two nonempty blocks would require at least four rows.
        return 0,1,num
    used=0
    for b in blocks:
        assert b&used==0 and b.bit_count()>=size and b<=end and prices[b]==v[b]*scale
        used|=b
    assert used==end and len(blocks)<=4
    return sum(v[b]for b in blocks),len(blocks),num
def run():
    cert=read('source/proofs')
    outrows=[];num=0
    for omit in ['all']+sorted(set(t['paper']for t in E)):
        d=part([r for r in E if r['paper']!=omit])
        papers=sorted(set(d['paper']))
        totals=defaultdict(int);count=defaultdict(int)
        for p in papers:
            v=certvalues(d,p)
            for size in [1,2]:
                row,=[s for s in cert if (s['omit'],s['paper'],s['min_size'])==(omit,p,str(size))]
                optimum,k,nq=certify(row,v);num+=nq
                count[size]=max(count[size],k)
                for j in range(2):totals[size,j]+=optimum*(d['w'][d['paper'].index(p)]if j else 1)
        for size,wt in product((1,2),('rows','papers')):
            j=int(wt=='papers')
            t=totals[size,j];den=d['den'][j]*24*len(d['r']);u=gain(d)[j]*24*len(d['r'])
            assert u>0 and 2*t<u
            outrows.append([omit,size,wt,len(d['Y']),count[size],t,u,den,t/den,u/den,t/u])
    write('ceilings','omit min_size weight n blocks value_units gain_units unit ceiling gain share',outrows)
    b=[1]
    for i in range(1,17):b.append(sum(comb(i-1,j)*b[j]for j in range(i)))
    print(num,'integer inequalities verified;',prod(b[z]for z in Counter(r['paper']for r in E).values()),'partitions.')
if __name__=='__main__':run()
