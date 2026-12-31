"""Consistency checks that run from either package."""
from analysis import *
from hashlib import sha256
def checks():
    centers={m:{}for m in algs};dup=set()
    for r in read('source/centers'):
        centers[r['method']][int(r['pore'])]=complex(float(r['x_nm']),float(r['y_nm']))
    for r in read('source/overlap'):
        for k in ['pore1','pore2']:dup.add((r['method'],int(r[k])))
    def nn(X,Y):
        Z={}
        for a,x in X.items():
            (d,b),(e,_)=sorted((abs(x-y),b)for b,y in Y.items())[:2]
            if d<e and d<=30:Z[a]=b
        return Z
    A=nn(centers['GA'],centers['G5M']);B=nn(centers['G5M'],centers['GA'])
    P={(a,b)for a,b in A.items()if B.get(b)==a}
    assert len(P)==947
    PP={(a,b)for a,b in P if ('GA',a) not in dup and ('G5M',b) not in dup}
    X=read('source/epochs')
    assert len(PP)==942 and PP=={(int(r['GA']),int(r['G5M']))for r in X}
    assert len(X)==len(set((r['method'],r['id'])for r in X))==23066
    pair=read('pairs');assert len(pair)==3724
    W=read('witness')
    k=lambda r:(r['method'],r['a'],r['b'])
    T=defaultdict(list)
    for r in W:
        x,y,u,v,t=[float(r[z])for z in ('x','y','moved_x','moved_y','radius')]
        assert abs(hypot(x-u,y-v)-t)<2e-9
        T[k(r)].append(complex(u,v))
    for r in pair:
        p=T[k(r)]
        assert len(p)==(2 if r['limit']=='cutoff'else 3)
        assert abs(abs(p[0]-p[1])-(20 if len(p)==2 else abs(p[0]-p[2])))<2e-9
    V=read('visits');assert len(V)==40964
    for r in V:
        if r['whole']=='1' or r['local']=='1':assert r['either_hit']=='1'
    assert sum(r['displacement']!='' for r in V)==34037
    assert sum(r['local']=='1' for r in V)==31050
    S=read('simulation/summary')
    assert len(S)==1440
    for r in S:
        assert int(r['tp'])+int(r['fp'])==int(r['retained'])
        assert int(r['tp'])+int(r['missed'])==int(r['visible_pairs'])
        assert int(r['fp'])==sum(int(r[k])for k in ('fp_zero_mates','fp_one_mate','fp_both_mates'))
        if r['noise']in ('none','disk2','disk5') and r['rule']=='exact' and float(r['eps_nm'])>={'none':0,'disk2':2,'disk5':5}[r['noise']]:assert not int(r['fp'])
    assert sum(int(r['ref'])for r in read('simulation/audit')if r['mag']!='all')==144000
    score={(r['source'],r['subset'],r['score']):float(r['auc'])for r in read('scores') if r['strata']=='all'}
    for r in read('decomposition'):
        if r['shift']=='0'and r['gate']=='10'and r['center']=='0':
            for s in ['all','linked']:assert abs(score[r['source'],s,r['score']]-float(r[s+'_auc']))<1e-9
    for r in read('compatibility'):
        assert int(r['pairs'])==sum(int(r[x])for x in ['failed','must','never','maybe'])
        assert int(r['fail'])<=int(r['drop'])
    print('Checked critical examples, change across versions, simulation counts and cross-readout results.')
if __name__=='__main__':
    checks()
    f=root/'source/frozen.md'
    if f.exists():
        items=[line.strip().split('  ')for line in f.read_text(encoding='utf8').splitlines()if line.startswith('    ')]
        assert len(items)>=30
        for code,path in items:assert sha256((root/path).read_bytes()).hexdigest()==code,path
        print(len(items),'files match the stored hashes.')
