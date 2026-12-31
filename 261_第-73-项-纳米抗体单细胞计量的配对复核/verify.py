"""Cross-check outputs, including numerical bounds, all 20 nm dual certificates and blind source hashes."""
from analysis import *
from hashlib import sha256
from math import isclose, floor
def checks():
    C=cells()
    assert len(C)==15 and len(read('source/cells'))==45 and len(read('source/checks'))==30
    assert len(read('source/shared'))==30
    assert {i for i,v in C.items()if not v[0][3]}=={'S1','S2'}
    assert [(v['state'],v['outcome'],v['smaller'],v['equal'],v['larger'])for v in read('leaveout') if v['omit']=='none']==[('S','count','9','0','0'),('S','dimer','5','0','2'),('U','count','6','0','0'),('U','dimer','2','1','3')]
    for t in read('totals'):
        assert 1<float(t['best_round'])<=float(t['after'])<=float(t['worst_round'])<float(t['before'])
        assert float(t['min_X_over_R'])>1
    for r in read('scaling'):
        if r['omit']!='none':continue
        T={i:v for i,v in C.items()if r['state']=='all'or i[0]==r['state']}
        # Two-method lower bound independently of any other method.
        lower=max((v[j][0]*(v[k][2]-.5)/(v[k][0]*(v[j][2]+.5))*u[k][0]*(u[j][2]-.5)/(u[j][0]*(u[k][2]+.5)))**.5 for u,v in product(T.values(),repeat=2)for j,k in combinations(range(3),2))
        assert isclose(float(r['minimum_ratio']),lower)
    for r in read('source/checks'):
        j='GEI'.index(r['method'])
        k=['T','R','p','raw','adjusted'].index(r['field'])
        assert isclose(float(r['reported']),avg(v[j][k]for i,v in C.items()if i[0]==r['state'] and v[j][k]!=None))
    for r in read('partitions'):
        n,k=int(r['n']),int(r['groups'])
        assert int(r['cases'])==sum((-1)**(k-i)*factorial(k)*i**n//(factorial(i)*factorial(k-i))for i in range(k+1))//factorial(k)
        D=[int(z['change_abs'])for z in read('pair_shifts')if z['state']==r['state']and z['pair']==r['pair']]
        # Extremal mean: isolate k-1 smallest or largest and group all others.
        for key,desc in [('min',False),('max',True)]:
            a=sorted(D,reverse=desc)
            assert isclose(float(r[key]),(sum(a[:k-1])+avg(a[k-1:]))/k)
    z=[r for r in read('pair_robust')if r['pair']=='EI'and r['state']=='S'][0]
    assert z['larger']=='8' and float(z['drop_round_lo_outer'])==1.25
    assert [r['cell']for r in read('pair_tolerance')if float(r['min_pp'])>.5]==['U2']
    assert all(float(r['free_low'])<=float(r['free_high'])for r in read('spans'))
    assert [int(r['leq'])for r in read('permutation')]==[933120,481532,750822,518400,177192,177192]
    assert [sum(int(r['multiplicity'])for r in read('histogram')if r['state']==s)for s in 'SU']==[25401600,518400]
    pts=defaultdict(dict)
    for r in read('source/points'):
        pts[r['cloud']][int(r['record'])]=float(r['x'])*130,float(r['y'])*130
    perfect=[r for r in read('distances')if r['equal']==r['n']]
    assert len(perfect)==7 and sum(int(r['n'])for r in perfect)==25504
    assert len({r['file']for r in perfect})==7
    for r in read('matching'):
        if r['nm']!='20':continue
        a,b=r['left'],r['right'];L,R=pts[a],pts[b]
        P=[(int(t['row_left']),int(t['row_right']),t['cover'])for t in read('certificate')if (t['left'],t['right'])==(a,b)]
        assert len({x for x,y,z in P})==len({y for x,y,z in P})==len(P)==int(r['maximum'])
        A={x for x,y,z in P if z=='left'};B={y for x,y,z in P if z=='right'}
        assert len(A)+len(B)==len(P)
        bucket=defaultdict(list)
        for j,(x,y) in R.items():bucket[floor(x/20),floor(y/20)].append(j)
        pairs={(i,j)for i,(x,y) in L.items()for u,v in product(range(-1,2),repeat=2)for j in bucket.get((floor(x/20)+u,floor(y/20)+v),()) if (x-R[j][0])**2+(y-R[j][1])**2<=400}
        assert len(pairs)==int(r['edges']) and all((x,y)in pairs for x,y,z in P)
        assert all(x in A or y in B for x,y in pairs)
    print('Verified paired and missing counts, gain bounds, all partition extremes, permutations and dual certificates.')
if __name__=='__main__':
    checks()
    f=root/'source/frozen.md'
    if f.exists():
        items=[line.strip().split('  ')for line in f.read_text(encoding='utf8').splitlines()if line.startswith('    ')]
        assert len(items)>=28
        for code,path in items:assert sha256((root/path).read_bytes()).hexdigest()==code,path
        print(len(items),'files match the stored hashes.')
