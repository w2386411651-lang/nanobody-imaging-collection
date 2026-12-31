"""Size-preserving random partitions of the same 65 triples."""
from cube import *
from random import Random
def cents(rs,key):
    a=vec(rs,key);b=[round(100*v)for v in a];assert all(abs(k-100*v)<1e-7 for k,v in zip(b,a));return b
rows=sum(G.values(),[])
tags=[list(G).index(x['group']) for x in rows]
Y,A,B=[cents(rows,key) for key in ['target','old','new']]
U,W=sorted(A),sorted(B)
orders=list(product(ranks(A),ranks(B)))
def lc(v,r):return sum(abs(v[k]-Y[i])for k,i in enumerate(r))
fixed=[[lc(U,a),lc(W,a),lc(U,b),lc(W,b)]for a,b in orders]
def mixed(a,b,g):
    parts=[[] for _ in G]
    for rank,i in enumerate(a):parts[g[i]].append(rank)
    x=z=0
    for i in reversed(b):
        h=parts[g[i]].pop()
        x+=abs(Y[i]-U[h]);z+=abs(Y[i]-W[h])
    return x,z
den=6*len(orders)*len(Y)*100
def calc(g):
    gsum=rsum=0
    for (a,b),(h0,h1,h6,h7) in zip(orders,fixed):
        h2,h3=mixed(b,a,g)
        h4,h5=mixed(a,b,g)
        gsum+=2*(h0-h2)+h1-h3+h4-h6+2*(h5-h7)
        rsum+=2*(h0-h4)+h1-h5+h2-h6+2*(h3-h7)
    return (sum((p-q)*6 for p,_,_,q in fixed)-gsum-rsum,gsum,rsum)
def run_random():
    t=calc(tags)
    check=next(x for x in read('attribution')if (x['sample'],x['weight'],x['before'])==('main','rows','old'))
    assert all(abs(z/den-float(check[k]))<1e-8 for z,k in zip(t,'VGR'))
    results=[];N=20000
    for mode in ['all','method']:
        seed=20261231
        rng=Random(seed)
        strata=defaultdict(list)
        for i,r in enumerate(rows):strata[r['method']if mode=='method'else '*'].append(i)
        runs=[]
        for j in range(N):
            g=tags[:]
            for ids in strata.values():
                v=[tags[i]for i in ids];rng.shuffle(v)
                for i,x in zip(ids,v):g[i]=x
            runs.append(calc(g))
        for k,obs,v in zip('VGR',t,zip(*runs)):
            v=sorted(v);ge=sum(x>=obs for x in v);le=sum(x<=obs for x in v)
            se=sqrt(ge/N*(1-ge/N)/N)
            results.append([mode,seed,N,k,obs/den,avg(v)/den,*[v[int(N*q)-1]/den for q in [.025,.5,.975]],ge,le,ge/N,le/N,se,sqrt(le/N*(1-le/N)/N)])
    write('partition','mode seed n component observed mean q025 median q975 ge le prop_ge prop_le mcse_ge mcse_le',results)
if __name__=='__main__':run_random()
