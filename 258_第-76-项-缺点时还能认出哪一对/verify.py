"""Consistency checks that run from either package."""
from analysis import *
from hashlib import sha256
def checks():
    C=read('source/registration');W=read('source/coverage');P=read('source/choices')
    assert len(C)==1777 and len(W)==3552 and len(P)==39072
    assert sum(int(r['early']) for r in C)==876028
    assert sum(int(r['late'])for r in C if r['eligible']=='1')==1358356
    assert all(float(r['max_error'])<.004 for r in C if r['eligible']=='1')
    assert len({(r['sample'],r['id'])for r in C})==len(C)
    assert all(r['frames']==r['late']for r in W)
    assert [(r['sample'],r['id'])for r in C if r['eligible']=='0']==[('E','269')]
    F={(r['sample'],r['id'],r['method']):r for r in W}
    assert sum(comb(int(r[r['method']]),int(r['k']))for r in W)==80810
    for r in P:
        x=F[r['sample'],r['id'],r['method']]
        assert int(r['sets'])==comb(int(r['points']),int(r['k']))
        assert 0<=float(r['lower'])<=float(r['score'])<=float(r['upper'])<=1
        if r['window']=='late'and r['rule']in ('uniform','all'):
            orig=x['raw_5' if r['rule']=='all'else'even_5']
            assert abs(float(r['score'])-float(orig))<1e-9
    for r in read('real'):
        assert int(r['angular'])==dict(GA=1373,G5M=2761)[r['method']]
    T=read('simulation/ring_bounds')
    assert len(T)==18000 and len(set(tuple(list(x.values())[:4])for x in T))==18000
    a=max(float(q['max_pair']) for q in T);b=min(float(q['min_other'])for q in T)
    assert 18.87064<a<18.87065 and 20.60204<b<20.60205 and all(int(q['edges20'])==8 for q in T)
    for r in read('simulation/extremes'):
        assert abs(hypot(float(r['x1'])-float(r['x2']),float(r['y1'])-float(r['y2']))-float(r['distance']))<1e-9
    R=read('simulation/repair');assert len(R)==2160
    G=defaultdict(dict)
    for r in R:
        G[r['mag'],r['radius_sd'],r['k'],r['mask'],r['noise'],r['method']][r['split']]=r
        assert int(r['loss'])==int(r['truth'])+int(r['called'])-2*int(r['matched'])
        if r['method']=='d20' and r['noise']=='0':assert r['loss']=='0'
    for u in G.values():
        for k in ['truth','called','matched','loss','extra','missed','equal_count_wrong_pairs']:
            assert int(u['all'][k])==int(u['first'][k])+int(u['second'][k])
    print('Validated all grids, subset averages, all 18,000 ring bounds and simulation comparisons.')
if __name__=='__main__':
    checks()
    f=root/'source/frozen.md'
    if f.exists():
        items=[line.strip().split('  ')for line in f.read_text(encoding='utf8').splitlines()if line.startswith('    ')]
        assert len(items)>=30
        for code,path in items:assert sha256((root/path).read_bytes()).hexdigest()==code,path
        print(len(items),'files match the stored hashes.')
