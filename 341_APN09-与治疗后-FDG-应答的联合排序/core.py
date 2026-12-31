"""Aggregate-only APN09 follow-up. Score units in this file are 0.01 SUV."""
from math import comb,sqrt,erfc,exp
from collections import Counter
from fractions import Fraction as F
from itertools import product
import source as s
from source import require


def readbars():
    return tuple(sorted(round((735-y)*70/721)*10 for y,k in block.items() for _ in range(k))
                 for block in (s.BLUE,s.ORANGE))

A,O=readbars()
M=27*23


def u(p,n):
    return F(sum(2*int(x>y)+int(x==y) for x in p for y in n),2)


def grade(p,n):
    return u([i for i,c in enumerate(p) for _ in range(c)],
             [i for i,c in enumerate(n) for _ in range(c)])


T=grade(s.P,tuple(y-x for x,y in zip(s.P,s.ALL)))
S=u(A,O)
FDT=grade((4,16,16),(5,6,3))
require((T,S,FDT)==(F(781,2),F(665,2),338),'Score definitions')


def margins():
    # Blocks A,B,C,D,E are defined in the report. B = surgical non-MPR/FDG+.
    out=[]
    for e in product(range(4),repeat=3):
        if sum(e)!=4:continue
        d=tuple(3-x for x in e)
        c=tuple(x-y for x,y in zip((5,6,3),e))
        b=tuple(x-y for x,y in zip(s.N,c))
        if min(b)<0:continue
        require(tuple(x+y+z for x,y,z in zip(s.P,b,d))==(4,16,16),'FDG margin')
        out.append((s.P,b,c,d,e))
    return out


def check_ct(ct):
    # CT responses per block imply all CT totals in Tables 2 and 3.
    a,b,c,d,e=ct
    return (all(0<=x<=n for x,n in zip(ct,[27,4,10,5,4])) and a==23 and b+c==4
            and a+b+d==30 and c+e==2 and d+e==5)


def tables(path):
    import pypdf
    s.check(path)
    page=' '.join(pypdf.PdfReader(path).pages[0].extract_text().split())
    for t in ['12 2 14 Response 6 30 36 Total 18 32 50',
              '10 0 10 Response 4 27 31 Total 14 27 41',
              '10 4 14 Response 4 23 27 Total 14 27 41']:
        require(t in page,'Supplement margin: '+t)


def penalty(scores):
    return sum(c**3-c for c in Counter(scores).values())


def normal(z,q,n=36,m=14,cc=True):
    var=n*m/12*(n+m+1-q/((n+m)*(n+m-1)))
    return erfc(max(0,abs(float(z)-n*m/2)-.5*cc)/sqrt(2*var))


def doubled_ranks(v):
    rank={}
    below=0
    for x,k in sorted(Counter(v).items()):
        rank[x]=2*below+k+1
        below+=k
    return [rank[x] for x in v]


def exact(p,n):
    # Conditional permutation, two-sided by absolute distance to null mean.
    total=len(p)+len(n)
    k=len(n)
    ranks=doubled_ranks(p+n)
    dp=[Counter() for i in range(k+1)]
    dp[0][0]=1
    for r in ranks:
        for j in range(k,0,-1):
            for t,m in dp[j-1].items():dp[j][t+r]+=m
    need=abs(sum(ranks[-k:])-k*(total+1))
    require(sum(dp[k].values())==comb(total,k),'Permutation mass')
    return F(sum(m for t,m in dp[k].items() if abs(t-k*(total+1))>=need),comb(total,k))


def tissue_p(v,labels):
    ranks=doubled_ranks(v)
    sums=tuple(sum(r for r,j in zip(ranks,labels) if j==g) for g in range(3))
    q=penalty(v)
    z=F(sums[-1]-19*20,2)
    kw=(12/(50*51)*sum(t*t/4/n for t,n in zip(sums,s.ALL))-153)/(1-q/(50**3-50))
    return dict(grade_rank_sums_x2=sums,high_U=str(z),kw_p=exp(-kw/2),
                high_p_cc=normal(z,q,19,31),high_p=normal(z,q,19,31,False))


def synthetic(upper):
    # Deliberately artificial completions, unrelated to individual records.
    def refine(xs):return [{230:233,340:337,350:348}.get(x,x) for x in xs]
    a=refine(A)
    b=refine(O[-4:])
    c=refine(O[:-4])
    d=[337]+([416,418,421,424] if upper else [551,563,575,587])
    e=[282,410,412,414]
    return a,b,c,d,e
