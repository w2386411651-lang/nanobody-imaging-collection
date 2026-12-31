"""Independent arithmetic and distribution checks for the compact numerical record."""
from analysis import *
from hashlib import sha256
from math import isclose
def checks():
    d=read('segments');N=len(d)
    assert N==942==len({x['GA']for x in d})==len({x['G5M']for x in d})
    assert [int(x['missing'])for x in read('table')]==[8,8,8,32]
    assert len(read('sweep'))==48
    assert len(read('source/xyz'))==25103
    assert len(read('source/ref_sources'))==28
    assert sum(int(r['events'])for r in read('source/ref_sources'))==3614935
    assert sum(float(r['leave_two_ratio_min'])>1 for r in read('reference_dark'))==9
    assert len(read('overlap'))==188
    Z=defaultdict(Counter)
    for r in read('subset_law'):Z[r['GA'],r['method']][int(r['two'])]=int(r['subsets'])
    out=Counter();n=0
    for r in d:
        vec=[[int(r[a+'_'+b+str(i)])for b in rings for i in range(1,9)]for a in algs]
        k=min(map(sum,vec));n+=int(sum(vec[0])==sum(vec[1]))
        for a,t in zip(algs,vec):
            q=sum(t)
            # Probability of retaining a specified pair, then none of the other members of its segment.
            mu=0
            for x in t:
                if x<2:continue
                v=F(k*(k-1),q*(q-1))
                for j in range(x-2):
                    if q-k<=j:v=0;break
                    v*=F(q-k-j,q-2-j)
                mu+=comb(x,2)*v
            D=Z[r['GA'],a]
            assert sum(D.values())==comb(q,k)
            assert mu==F(sum(j*b for j,b in D.items()),comb(q,k))
            out[a]+=mu;out[a+'raw']+=t.count(2)
            assert q<32
        assert not(min(Z[r['GA'],algs[0]])<=max(Z[r['GA'],algs[1]]) and min(Z[r['GA'],algs[1]])<=max(Z[r['GA'],algs[0]])) or bool(set(Z[r['GA'],algs[0]])&set(Z[r['GA'],algs[1]]))
    assert n==59 and out['GAraw']==1373 and out['G5Mraw']==2761
    assert isclose(float((out['G5M']-out['GA'])*100/(16*N)),2.21056970484)
    assert [sum(int(x['total'])>0 for x in read('unavoidable')if x['method']==a)for a in algs]==[5,22]
    s=next(r for r in read('spacing')if r['sample']=='same'and r['plane']=='xyz'and r['width']=='3')
    assert isclose(float(s['pp']),.411818100283)
    assert all(float(x['same_pore_pp'])>0 for x in read('rotation'))
    assert sum(x['inside']=='1'for x in read('phase_matches'))==0
    print('Matched 942 distinct pore pairs, all exact subset expectations and reference totals.')
if __name__=='__main__':
    checks()
    f=root/'source/frozen.md'
    if f.exists():
        items=[line.strip().split('  ')for line in f.read_text(encoding='utf8').splitlines()if line.startswith('    ')]
        assert len(items)==41
        for code,path in items:assert sha256((root/path).read_bytes()).hexdigest()==code,path
        print(len(items),'files match the stored hashes.')
