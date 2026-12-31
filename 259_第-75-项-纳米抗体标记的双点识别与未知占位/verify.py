"""Independent identity and arithmetic checks."""
from analysis import *
from hashlib import sha256
def checks():
    locs=read('source/groups')
    assert len(locs)==1777==len({(q['sample'],q['id'])for q in locs})
    assert sum(int(r['n'])for r in locs)==876028
    assert sum(int(r['used_rows'])for r in read('source/validation'))==865556
    assert len(read('source/members'))==38
    assert len(read('source/detections'))==43846
    assert len(read('thresholds'))==18*501
    for u,v in zip(read('integrals'),read('spans'),strict=True):
        assert u['sample']==v['sample']and u['type']==v['type']
        assert abs(float(u['diff'])-float(v['integral']))<1e-10
    T=defaultdict(Counter);Q=Counter()
    for p in read('aligned'):
        u,v=map(float,[p['u'],p['v']]);key=p['sample'],p['id'],p['method'];Q[key]+=1
        J=[i for i,(x,y)in enumerate(nominal())if (u-x)**2+(v-y)**2<25]
        assert len(J)==int(p['matched'])
        if J:
            assert int(p['site'])==J[0];T[key][J[0]]+=1
    diff=defaultdict(dict)
    for row in read('cases'):
        s,i=row['sample'],row['id'];k=int(row['k']);W=[]
        for t,a in enumerate(algs):
            g='AB'[t];key=s,i,a;n=Q[key];assert n==int(row['n_'+g])
            assert int(row['H_'+g])==len(T[key])
            V=[]
            for j in range(12):
                c=T[key][j]
                assert c==int(row[g+str(j)])
                V.append(1-F(comb(n-k,c),comb(n,c)))
            assert abs(float(sum(V))-float(row['E_'+g]))<1e-9
            W.append(V)
        for j in range(12):diff[s][i,str(j)]=W[1][j]-W[0][j]
    for r in read('missing'):
        if r['radius']=='5'and r['type']=='equalized':
            v=sorted(diff[r['sample']].values(),reverse=True);m=int(r['budget']);n=int(r['first_tie'])
            assert sum(v[n-1:])>0>=sum(v[n:])
            assert abs(float(sum(v[m:]))/int(r['N'])-float(r['exact_lower']))<1.e-9
            assert float(r['lower'])<0<float(r['upper'])
    assert diff['E']['3','4']==diff['E']['14','6']==1
    assert 1<sum(diff['E'].values())<2
    assert [r['square_shortfall'] for r in read('denominator') if r['file']=='54']==['268']
    assert sha256((root/'source/pores.csv').read_bytes()).hexdigest()=='52deb76b8d75fb0f6c4a8f628f2cd5c0016ca7bc6eebabf7d9db75bef1595b6a'
    Z=read('source/pores')
    assert len(Z)==942==len({r['GA']for r in Z})==len({r['G5M']for r in Z})
    probs={};D=defaultdict(F);worst=[];best=[];fixed=[];coupled=[]
    for r in Z:
        u,v=r['GA'],r['G5M']
        z=[[int(r[a+'_'+b+str(i)])for b in ['CR','NR']for i in range(1,9)]for a in algs]
        k=min(map(sum,z))
        for mode in ('raw','equalized'):
            X,Y=([int(h==2)if mode=='raw' else (F(comb(k,2)*comb(sum(V)-k,h-2),comb(sum(V),h))if h>=2 else F(0)) for h in V]for V in z)
            D[mode]+=sum(Y)-sum(X);probs[mode,u,v]=X,Y
            if mode=='equalized':
                for t in [0,8]:
                    a=sorted(X[t:t+8]);b=sorted(Y[t:t+8])
                    worst.extend(y-x for x,y in zip(a,reversed(b)))
                    best.extend(y-x for x,y in zip(a,b))
                fixed.extend(y-x for x,y in zip(X,Y))
                coupled.append(sum(Y)-sum(X))
    def tipping(V):
        total=D['equalized']
        for j,q in enumerate(sorted(V,reverse=True),1):
            total-=q
            if total<=0:return j
    assert [tipping(V)for V in [worst,fixed,best,coupled]]==[351,360,412,212]
    assert D['raw']==1388 and 333<D['equalized']<334
    H=defaultdict(list)
    for r in read('witness'):H[tuple(list(r.values())[:4])].append(r)
    for r in read('tipping'):
        if not r['first_zero_or_below']:continue
        key=tuple(list(r.values())[:4]);mode,orient,scene,rule=key
        W=H[key]
        assert len(W)==int(r['first_zero_or_below'])
        pairs=defaultdict(list);erased=F(0)
        for q in W:
            a=q['GA'];b=q['G5M'];X,Y=probs[mode,a,b]
            if scene=='omit_pore':d=sum(Y)-sum(X)
            else:
                ring=q['ring'];i=int(q['GA_sector'])-1;j=int(q['G5M_sector'])-1
                t=8*(ring=='NR');d=Y[t+j]-X[t+i];pairs[a,ring].append((i,j))
            assert abs(float(d)-float(q['erased']))<1.e-9
            erased+=d
        if scene!='sector':assert len(W)==len(set(q['GA']for q in W))
        shifts=defaultdict(set)
        for (a,ring),p in pairs.items():
            assert len(set(i for i,j in p))==len(set(j for i,j in p))==len(p)
            c={(j-i)%8 for i,j in p}
            shifts[a].update(c)
            if orient=='fixed':assert c=={0}
            if orient in ['cyclic','coupled']:assert len(c)==1
            if orient=='dihedral':assert len(c)==1 or len({(i+j)%8 for i,j in p})==1
        if orient=='coupled':assert all(len(c)==1 for c in shifts.values())
        mul=2 if rule=='symmetric'and scene!='omit_pore' else 1
        assert mul*erased>=D[mode] and float(r['before'])>0
        assert abs(float(D[mode]-mul*erased)-float(r['after']))<1.e-9
    cases=len(H)
    H=defaultdict(list)
    for r in read('alignment_witness'):H[tuple(list(r.values())[:3])].append(r)
    assert len(H)==16
    for row in read('ceiling'):
        mode,o,m=tuple(list(row.values())[:3]);V=H[mode,o,m];assert len(V)==1884
        shifts=defaultdict(set);U=[];diffs=[]
        assert len({(r['GA'],r['ring']) for r in V})==1884
        for r in V:
            a,b=r['GA'],r['G5M'];X,Y=probs[mode,a,b]
            t=8*(r['ring']=='NR');s,h=int(r['sign']),int(r['shift']);shifts[a].add(h)
            assert abs(s)==1 and (s==1 or o=='dihedral')
            for i in range(8):
                rank=int(r['rank'+str(i+1)])
                d=Y[t+(s*i+h)%8]-X[t+i];diffs.append(d)
                if rank:U.append((rank,d))
        if o in ('coupled','global'):assert all(len(w)==1 for w in shifts.values())
        if o=='global':assert len(set(r['shift']for r in V))==1
        U.sort();k=int(row['max_first_zero_or_below']);c=1+(m=='symmetric')
        assert [i for i,d in U]==list(range(1,k+1))
        assert [d for i,d in U]==sorted(diffs,reverse=True)[:k]
        assert D[mode]==sum(diffs) and D[mode]-sum(d for i,d in U[:-1])*c>0>=D[mode]-sum(d for i,d in U)*c
    print('All 16 upper constructions and 30144 ring assignments matched.')
    print('Verified 1777 grids, exact integrals, 942 pore pairs and all',cases,'lower-bound constructions.')
if __name__=='__main__':
    checks()
    f=root/'source/frozen.md'
    if f.exists():
        items=[line.strip().split('  ')for line in f.read_text(encoding='utf8').splitlines()if line.startswith('    ')]
        assert len(items)>=30
        for code,path in items:assert sha256((root/path).read_bytes()).hexdigest()==code,path
        print(len(items),'files match the stored hashes.')
