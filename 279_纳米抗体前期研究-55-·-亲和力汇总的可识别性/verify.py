"""Independent reconstruction of every sample certificate using the pair-difference identity.
Also test known positives, the equality family, limits, and counts."""
from study import *
from itertools import combinations
from random import Random
def check_samples(rows):
    cert={r['id']:r for r in inp('certificates')}
    tested=0
    for r in rows:
        if r['reason']!='sample':continue
        k=cert[r['certificate']]
        assert (r['table'],r['row'],r['n'],int(r['error']=='SD'))==(k['table'],k['row'],k['n'],int(k['sd']))
        orig=next(v for v in inp('source/'+r['table'])if v['row']==r['row'])
        n=int(k['n']);q=[F(x)for x in k['normalized'].split()]
        X=[v*F(orig['X'])for v in q[:n]];Z=[v*F(orig['Z'])for v in q[n:]]
        assert min(X+Z)>0 and len(q)==2*n
        B=pcheck.boxes(orig,F(r['width']))
        for j,col in enumerate([X,[a*b for a,b in zip(X,Z)],Z]):
            assert B[j][0]*n<sum(col)<B[j][1]*n
            ss=sum((a-b)**2 for a,b in combinations(col,2))/n/(n-1)/(1 if int(k['sd']) else n)
            assert B[j+3][0]**2<ss<B[j+3][1]**2
        tested+=1
    print('Paired-difference confirmations',tested)
def controls():
    rng=Random(5511)
    def stat(x,n,sd):
        m=sum(x)/F(n)
        return (m,m),root(sum((u-m)**2 for u in x)/(n-1)/(1 if sd else n))
    counts=0
    for n in range(2,9):
        for sd in (0,1):
            for _ in range(90):
                x,z=[[F(rng.randint(1,1000),rng.choice([1,3,13]))for j in range(n)]for i in range(2)]
                cols=[x,[a*b for a,b in zip(x,z)],z]
                B=tuple(t for pair in zip(*(stat(k,n,sd)for k in cols)) for t in pair)
                assert realtest(B,n,sd)=='open'
                if n>=3:assert not amgm(B,n,sd)
                if n==3:assert not tri(B,sd)
                counts+=1
    print('Known positive control boxes',counts)
    for n in range(3,21):
        for s in [F(k,20)for k in range(1,20)]:
            d=2*s*s/(6+s*s)
            x=[1-d,1-d,1+2*d]+[F(1)]*(n-3)
            z=[1+s,1-s]+[F(1)]*(n-2)
            y=[a*b for a,b in zip(x,z)]
            assert all(sum(k)==n for k in (x,y,z))
            ss=lambda k:sum((a-1)**2 for a in k)
            assert ss(y)+ss(x)==ss(z)
            assert sum((a-1)*(b-1)for a,b in zip(x,y))==sum((a-1)**2*c for a,c in zip(x,z))>0
    assert 25**2*2==1154+4*24
    print('Exact coincidences',18*19)
def limits():
    for row in inp('source/limits'):
        (a,A),(b,D),(c,C),(u,U),_,(w,W)=box(dict(row,v='1'),F(1,2))
        lo=max(c,b/A);hi=min(C,D/a)
        assert lo<=hi and lo*u/min(A,D/lo)<=W and hi*U/max(a,b/hi)>=w
    print('Limit checks',len(inp('source/limits')))
if __name__=='__main__':
    if not __debug__:raise ValueError('Run without -O')
    rows=inp('classification');assert len(rows)==264
    assert [(r['table'],r['row'],r['error'],r['width'])for r in rows if r['R']=='unknown']==[('reported','9','SD','1/2')]
    check_samples(rows);controls();limits()
    for a,b,c in [('AB','1/2',(11,0,3,3,1)),('CD','1/2',(11,0,3,0,0)),('E','1/2',(0,8,0,0,0)),('ABCD','1',(14,0,14,3,1)),('E','1',(0,7,0,1,0))]:
        z=Counter(r['status']for r in inp('joint')if r['width']==b and r['block']in a)
        assert tuple(z[t]for t in ['P_only','R_only','distinct','identical','neither'])==c
    print('PASS: two tables, 40 rows, 80 joint decisions, 264 R tests.')
