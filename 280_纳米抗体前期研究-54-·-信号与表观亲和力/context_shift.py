"""Within-panel context shift. Display no individual ordering."""
from comparison import *
from collections import Counter

def rows(method):
    t=[]
    for z in get('source/signal'):
        h,k=z['standard'],z['footnote']
        d={'standard':h,'standard_only':h if not k else '', 'merged':h or k,'merged_alt':k or h}[method]
        if d:t.append((-Q(d),Q(z['signal1']),None if z['signal2']=='nd'else Q(z['signal2']),decimal_half(z['signal1']),decimal_half(z['signal2'])if z['signal2']!='nd'else None,decimal_half(d)))
    return t
def gain(a,b,s,t):
    return 1+sign((a[s]-b[s])*(a[t]-b[t]))
def total(A,s,t):
    return sum(gain(a,b,s,t)for a,b in combinations(A,2))
def half(i):return str(Q(i,2))
def fill(allrows):
    # KD distinct in these sets. Missing values ordered by KD maximize agreement
    # with one another; each also chooses a best available gap individually.
    assert len({v[0]for v in allrows})==len(allrows)
    a=sorted((r for r in allrows if r[2] is not None),key=lambda z:z[2])
    assert len({x[2]for x in a})==len(a)
    b=sorted(r for r in allrows if r[2] is None)
    def outcomes(L):
        # Dynamic program merging fixed known order and chosen missing order
        dp={(0,0):(0,0)}
        for i in range(len(a)+1):
            for j in range(len(L)+1):
                t=[]
                if i:
                    u,v=dp[i-1,j]
                    w=sum(y[0]<a[i-1][0]for y in (a[:i-1]+L[:j]))
                    t.append((u+w,v+w))
                if j:
                    u,v=dp[i,j-1]
                    w=sum(y[0]<L[j-1][0] for y in (a[:i]+L[:j-1]))
                    t.append((u+w,v+w))
                if t:dp[i,j]=(min(u for u,v in t),max(v for u,v in t))
        return dp[len(a),len(L)]
    fixed=total(a,0,2)//2
    lo=outcomes(b[::-1])[0];hi=outcomes(b)[1]
    vals=[[sum((y[0]<x[0])==(j<i) for j,y in enumerate(a))for i in range(len(a)+1)]for x in b]
    assert lo==fixed+sum(map(min,vals))
    assert hi==fixed+sum(map(max,vals))+math.comb(len(b),2)
    return lo,hi
def profile(method):
    t=rows(method);n=len(t);s=[r for r in t if r[2] is not None];m=len(s)
    full=total(t,0,1);match=total(s,0,1);changed=total(s,0,2)
    maximum=math.comb(n,2);sub=math.comb(m,2)
    matrix=Counter((gain(a,b,0,1),gain(a,b,0,2))for a,b in combinations(s,2))
    z=score(sign((a[1]-b[1])*(a[2]-b[2]))for a,b in combinations(s,2))
    first=Counter()
    weights=[[gain(a,b,0,1) for a in t]for b in t]
    pairs=list(combinations(range(m),2))
    for indices in combinations(range(n),m):
        first[sum(weights[indices[i]][indices[j]]for i,j in pairs)]+=1
    assert sum(first.values())==math.comb(n,m)
    assert sum(x*k for x,k in first.items())==full*math.comb(n-2,m-2)
    at=lambda x:sum(k for q,k in first.items() if q<=x)
    loo=Counter()
    for i in range(m):
        rem=s[:i]+s[i+1:]
        loo[total(rem,0,1)-total(rem,0,2)]+=1
    lo,hi=fill(t)
    tab=[method,n,m,maximum,sub,half(full),half(match),half(changed),sum(first.values()),at(match),at(changed),half(min(first)),half(max(first)),lo,hi,math.ceil(full/2)-changed//2,maximum-sub,half(min(loo)),half(max(loo)),*z[1:]]
    return tab,matrix,first,loo
def run():
    aggregate=[];mat=[];hist=[];drops=[]
    for method in ['standard','standard_only','merged','merged_alt']:
        a,b,c,d=profile(method)
        aggregate.append(a)
        mat.extend([method,i-1,j-1,b[i,j]]for i,j in product(range(3),repeat=2))
        hist.extend([method,half(k),n]for k,n in sorted(c.items()))
        drops.extend([method,half(k),n]for k,n in sorted(d.items()))
    put('context','method groups common full_pairs matched_pairs full_first matched_first matched_second subsets le_first le_second min_subset max_subset second_min second_max need_to_match missing_pairs min_drop_delta max_drop_delta signal_agree signal_reverse signal_tie signal_score',aggregate)
    put('transition','method first second pairs',mat)
    put('subsets','method score frequency',hist)
    put('jackknife','method first_minus_second frequency',drops)
    for v in aggregate:print(*v)
if __name__=='__main__':run()
