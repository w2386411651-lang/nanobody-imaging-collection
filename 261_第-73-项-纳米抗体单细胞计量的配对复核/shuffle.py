"""Descriptive finite permutations. E and I carry both columns as pairs, G is fixed."""
from analysis import *
def enumerate_sums(G,E,I,scores):
    n=len(G)
    assert n in (6,7)
    # Pack both integer sums into one integer with no carry.
    for e in permutations(E):
        t=[[scores[g,a,b]for b in I]for g,a in zip(G,e)]
        if n==6:
            p,q,r,s,t1,u=t
            yield from (p[a]+q[b]+r[c]+s[d]+t1[h]+u[f]for a,b,c,d,h,f in permutations(range(6)))
        else:
            p,q,r,s,t1,u,v=t
            yield from (p[a]+q[b]+r[c]+s[d]+t1[h]+u[f]+v[j]for a,b,c,d,h,f,j in permutations(range(7)))
def main():
    results=[];histo=[]
    for k in 'SU':
        C=[c for i,c in cells().items() if i.startswith(k) and c[0][3]!=None]
        X,Y,Z=map(tuple,zip(*[[v[3:]for v in c]for c in C]));n=len(C)
        def val(a,b,c):return span([a[0],b[0],c[0]])*1000+span([a[1],b[1],c[1]])
        triples={p:val(*p)for p in product(X,Y,Z)}
        tallies=Counter(enumerate_sums(X,Y,Z,triples))
        N=factorial(n)**2
        assert N==sum(tallies.values())
        P=[Counter(),Counter(),Counter()]
        for z,f in sorted(tallies.items()):
            a,b=divmod(z,1000)
            histo.append((k,a,b,f))
            for L,v in zip(P,(a,b,b-a)):L[v]+=f
        actual=sum(val(*r)for r in zip(X,Y,Z))
        r,s=divmod(actual,1000)
        for j,target in enumerate((r,s,s-r)):
            L=P[j];mu=F(sum(f*u for u,f in L.items()),N*n)
            if j<2:
                A=[[v[j]for v in m]for m in (X,Y,Z)]
                assert min(L)==sum(map(span,zip(*map(sorted,A))))
                assert mu==F(sum(abs(x-y)for a,b in combinations(A,2)for x in a for y in b),2*n*n)
            low=sum(v for x,v in L.items()if x<=target)
            results.append((k,['raw','adjusted','change'][j],n,target,target/n,float(mu),min(L)/n,max(L)/n,low,N,100*low/N))
    write('permutation','state outcome n total observed_mean shuffled_mean min_mean max_mean leq total_arrangements leq_pct',results)
    write('histogram','state raw_sum adjusted_sum multiplicity',histo)
if __name__=='__main__':main()
