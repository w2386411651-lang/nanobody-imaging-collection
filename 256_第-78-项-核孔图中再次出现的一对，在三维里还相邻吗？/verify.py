"""Cross-check archived HDF5 audit, XY memberships, axial and shift summaries."""
from analysis import *
def checks():
    X=read('source/coordinates')
    assert len(X)==24681 and [{k:v[k]for k in list(v)[:5]}for v in X]==read('opt/coordinates')
    assert Counter(r['round']for r in X)=={'':9366,'1':2089,'2':3896,'3':6485,'4':2845}
    assert len(set((r['round'],r['round_row0'])for r in X if r['member']=='87'))==15315
    key=lambda r:tuple(int(r[c])for c in ('group','a','b','u','v'))
    audit=lambda r:tuple(int(r[c])for c in ('group','R_a','R_b','D_u','D_v'))
    A={audit(r):r for r in read('audit/original')}
    P={key(r):r for r in read('axial_pairs')if r['gate']=='10'and r['scheme']=='zero'}
    assert len(A)==336 and A.keys()==P.keys()
    for i,r in P.items():
        for k in ('alpha','beta'):assert abs(float(A[i][k])-float(r[k]))<1e-8
        assert A[i]['mutual_xyz_lt20']==r['pass3']
    H={k for k,r in P.items()if int(r['pass3'])}
    F={audit(r)for r in read('audit/fresh')}
    assert len(H)==2 and H==F&set(P) and len(F)==5
    assert F=={key(r)for r in read('rematch_examples')if r['connections']=='xy'and r['scheme']=='zero'and r['gate']=='10'}
    assert sum(min(abs(float(r['alpha'])),abs(float(r['beta'])))>=25 for r in P.values())==299
    assert sum(int(r['mR'])*int(r['mD'])for r in P.values())==15
    C=read('previous')
    assert int(C[1]['n'])==173 and int(C[1]['both_3d'])==0
    G=read('guarantees')
    assert len(G)==24 and all(r['upper']==r['robust']for r in G)
    for v in read('maximum_sets'):
        assert v['unresolved']=='0'
        if v['gate']=='10':assert [int(v[k])for k in ('best','distinct','intersection','union')]==[365,5,357,372]
    H=read('ceiling3d')
    assert len(H)==6 and all(r['best']==r['upper']for r in H)
    for r in read('planar'):
        assert int(r['shared'])+int(r['gained'])==int(r['pairs'])
    for r in read('rounds'):
        if r['set']=='xyz20' and r['split']=='0':
            assert r['pairs']=='1528' and r['same']=='64'
        if r['split']=='0':
            B=[v for v in read('channel_pair')if v['set']==r['set'] and v['r1']==v['r2']]
            assert sum(int(v['observed'])for v in B)==int(r['same'])
            assert abs(sum(float(v['expected'])for v in B)-float(r['expected']))<1e-7
    print('Matched all original IDs and axial outputs to independent HDF5 audit. Bounds and round checks passed.')
if __name__=='__main__':
    checks()
    f=root/'source/frozen.md'
    if f.exists():
        items=[line.strip().split('  ')for line in f.read_text(encoding='utf8').splitlines()if line.startswith('    ')]
        assert len(items)>=30
        for code,path in items:assert sha256((root/path).read_bytes()).hexdigest()==code,path
        print(len(items),'files match the stored hashes.')
