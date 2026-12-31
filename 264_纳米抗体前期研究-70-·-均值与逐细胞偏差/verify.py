"""Independent numerical checks. Python standard library."""
from analysis import *
from hashlib import sha256
from statistics import stdev
def close(a,b):
    assert abs(float(a)-float(b))<2e-7,(a,b)
def cells():
    s={(r['group'],int(r['sec'])):r for r in read('source/gil')}
    assert len(s)==361 and sum(not v['bg']for v in s.values())==16
    def get(g,t):
        z=[s[g,t+i]for i in (0,20,40)]
        return [sum(float(r[f's{k}'])-float(r['bg'])for r in z)for k in range(1,11)]
    for g,a,b in [('L',600,1200),('S',200,480)]:
        base=get(g,0)
        def delta(t):return [100*(x/v-1)for x,v in zip(get(g,t),base)]
        for r in read('window_grid'):
            if r['group']!=g:continue
            h,c=delta(int(r['H_start'])),delta(int(r['C_start']))
            close(r['gap'],100*(sum(map(abs,c))/sum(map(abs,h))-abs(sum(c)/sum(h))))
        h,c=delta(a),delta(b)
        r=next(v for v in read('moments')if v['group']==g and v['test']=='main')
        close(r['net_obs'],100*(1-sum(map(abs,c))/sum(map(abs,h))))
        close(r['net_avg'],100*(1-abs(sum(c)/sum(h))))
        for key,v in [('H',h),('C',c)]:
            n=len(v)
            # Separately evaluate all signed linear functionals on the moment sphere.
            m=sum(v)/n
            r0=sqrt(sum((x-m)**2 for x in v))
            hi=max(m*sum(sig)+r0*sqrt(sum((t-sum(sig)/n)**2 for t in sig))for sig in product((-1,1),repeat=n))
            d='U' if key=='H'else 'W'
            close(hi,r[d+'hi'])
            for edge in ['low','high']:
                y=[float(q['percent'])-100 for q in read('trials')if q['group']==g and q['stage']==key and q['end']==edge]
                assert min(y)>-100
                close(sum(y),sum(v));close(stdev(y),stdev(v))
                close(sum(map(abs,y)),r[d+edge[:2]])
        assert float(r['net_min'])<=float(r['net_obs'])<=float(r['net_max'])
    print('Raw window sums and extremal samples verified')
def spectral():
    for name in ('O_half','O_full','Y_loose_3_2_omit','Y_color_3_2_omit','Y_color_3_2_axis'):
        z={r['nm']:tuple((F(r[k+'_low']),F(r[k+'_high']))for k in P)for r in read('waves')if r['panel']==name}
        table=next(r for r in read('spectra')if r['panel']==name)
        for end,k,sgn in [('min','lower',-1),('max','upper',1)]:
            x=[r for r in read('attained')if r['panel']==name and r['end']==end]
            rate=F(x[0]['ratio'])
            close(100*rate,table[k])
            pts=[tuple(F(r[ch])for ch in P)for r in x]
            u,v,w,t=combine(pts);assert t==rate*u and u>0
            assert len(z)==len(pts)
            for p,r in zip(pts,x):assert all(float(a)-1e-5<=v<=float(b)+1e-5 for v,(a,b)in zip(p,z[r['nm']]))
        # Verify no better ratio using independent per-interval choices of equalities.
        b=ob(name[2:])if name[0]=='O'else yb(mask=name.split('_')[1],missing=name.split('_')[-1])
        for end,k,sgn in [('min','lower',-1),('max','upper',1)]:
            rate=F(next(r['ratio']for r in read('attained')if r['panel']==name and r['end']==end))
            val=0
            for v in b.values():
                edges=set(sum(v,()))
                val+=max(sgn*(abs(h-c)-abs(a-c)+(1-2*rate)*abs(a-h))for a,h,c in product(*[[p for p in edges if l<=p<=r]for l,r in v]))
            assert val==0
    q=read('source/normalized')
    z=[]
    for s in 'AHC':
        v=[1067-int(r['y'])for r in q if r['stage']==s]
        z.append([F(i,sum(v)) for i in v])
    u,v,w,t=combine(zip(*z))
    assert t==v and u==v+w
    close(S(t/u),77.239982333)
    write('composition_check','TV_AH TV_HC TV_AC distance_return',[[S(u/2),S(v/2),S(w/2),S(t/u)]])
    print('Spectral witnesses, bounds and the five-category distance verified')
def examples():
    a,b=[[(int(r['A']),int(r['H']),int(r['C']))for r in read('equal_tables') if r['example']==str(j)]for j in range(2)]
    for q in (a,b):
        for i,j in combinations(range(3),2):assert len(set((r[i],r[j])for r in q))==9
    assert [sum(i==k and i!=j for i,j,k in z)for z in (a,b)]==[0,3]
    # Two sets of triples with the same Euclidean distances and unequal L1 retracing.
    A=[(1,0),(0,0),(0,1)]
    B=[(3,4),(0,0),(-4,3)]
    for i,j in combinations(range(3),2):
        norm=lambda x,y:sum((p-q)**2 for p,q in zip(x,y))
        assert 25*norm(A[i],A[j])==norm(B[i],B[j])
    assert combine(zip(*A))[3]==0 and combine(zip(*B))[3]==3
    print('Common margins and Euclidean counterexample verified')
if __name__=='__main__':
    cells();spectral();examples()
    f=root/'source/frozen.md'
    if f.exists():
        items=[line.strip().split('  ')for line in f.read_text(encoding='utf8').splitlines()if line.startswith('    ')]
        assert len(items)>=22
        for code,path in items:assert sha256((root/path).read_bytes()).hexdigest()==code,path
        print(len(items),'files match the stored hashes.')
