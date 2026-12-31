"""Can a subset of the deposited object counts have the published integer moments?
Compare marginal summaries only. Nothing here recovers a historical selection.
"""
from collections import Counter,defaultdict
from math import sqrt
from analysis import read,write

def moments(xs):
    return len(xs),sum(xs),sum(x*x for x in xs)

def min_squares(m,t):
    # For m integers summing to t, smoothing any gap >= 2 decreases sum of squares.
    if m==0:
        assert t==0
        return 0,Counter()
    a,b=divmod(t,m)
    return (m-b)*a*a+b*(a+1)**2, +Counter({a:m-b,a+1:b})

def choose(data,hist):
    assert not (Counter(hist)-Counter(data.values()))
    return sorted(i for v,m in hist.items() for i in sorted(k for k,x in data.items() if x==v)[:m])

def text_ids(ids):
    return '|'.join(map(str,ids))

def main():
    moments_table=read('source/moments')
    sizes=defaultdict(set)
    for r in moments_table:
        if r['n']:
            sizes[r['set'],r['method']].add(int(r['n']))
    assert not (sizes['E','GA'] & sizes['E','G5M'])
    assert sizes['F','GA'] & sizes['F','G5M']=={284}
    cells=defaultdict(list)
    for r in read('source/groups'):
        cells[r['sample']].append(int(r['id']))
    detected=defaultdict(Counter)
    for r in read('source/detections'):
        detected[int(r['file'])][int(r['id'])]+=1
    sources=[]
    for r in read('source/counts'):
        s,a,i=r['sample'],r['method'],int(r['file'])
        if r['mode']!='filtered' and s not in 'EF':
            continue
        assert not set(detected[i]).difference(cells[s])
        sources.append((s,a,r['mode'],i,{k:detected[i][k] for k in cells[s]}))
    for i in (55,56):
        counts={int(r['id']):int(r['count']) for r in read('source/alternates') if int(r['file'])==i}
        assert set(counts)==set(cells['F'])
        sources.append(('F','GA','auxiliary',i,counts))
    rows=[]
    for s,a,mode,i,counts in sources:
        N,T,Q=moments(list(counts.values()))
        # E checks the largest feasible denominator per method separately.
        # F checks the unique common denominator. The others check the input cohort.
        wanted=284 if s=='F' else max(z for z in sizes[s,a] if z<=N)
        r,=[r for r in moments_table if (r['set'],r['method'],r['n'])==(s,a,str(wanted))]
        assert r['ddof']=='0'
        n,t,q=(int(r[key]) for key in ('n','sum','sumsq'))
        sd=sqrt(q/n-(t/n)**2)
        assert abs(t/n-float(r['mean']))<5.01e-11
        assert abs(sd-float(r['sd']))<5.01e-11
        m,u,v=N-n,T-t,Q-q
        lo=sum(sorted(counts.values())[:m])
        hi=sum(sorted(counts.values(),reverse=True)[:m])
        delta=max(0,u-hi,lo-u)
        floor=gap=cap=sd_cap=''
        max_ids=example_ids=''
        if not lo<=u<=hi:
            state='sum_impossible'
        else:
            floor,optimal=min_squares(m,u)
            gap=max(0,floor-v)
            cap=Q-floor
            sd_cap=sqrt(cap/n-(t/n)**2)
            # Certify the bound is attainable for all rows that passed the sum test.
            ids=choose(counts,optimal)
            assert moments([counts[k] for k in ids])==(m,u,floor)
            max_ids=text_ids(ids)
            if gap:
                state='squares_impossible'
            else:
                if i==52:
                    # Remove 11 pairs of elevens from the optimum and replace
                    # each pair by (10,12). The total stays fixed, squares rise by 22.
                    ids=choose(counts,{10:11,11:20,12:45})
                assert moments([counts[k] for k in ids])==(m,u,v)
                example_ids=text_ids(ids)
                state='subset_exists'
        if i==37:
            assert m==1 and u==v==0 and [k for k in sorted(counts) if not counts[k]]==[4,269]
        if i==54:
            assert (gap,cap,floor)==(268,24085,9633)
        rows.append([s,a,mode,i,N,T,Q,n,t,q,sd,m,u,v,lo,hi,delta,floor,gap,cap,sd_cap,state,
                     text_ids(k for k in sorted(counts) if counts[k]==0),max_ids,example_ids])
    write('denominator','sample method mode file N total squares n target_total target_squares target_sd '
          'removed_n removed_sum removed_squares min_sum max_sum sum_shortfall min_squares square_shortfall '
          'max_retained_squares max_retained_sd state zero_ids omit_for_max_sd omit_for_match',rows)
if __name__=='__main__':
    main()
