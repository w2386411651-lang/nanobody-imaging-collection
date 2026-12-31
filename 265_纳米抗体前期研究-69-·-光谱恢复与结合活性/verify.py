"""Checks using grid enumeration, marginalization, path inequalities and interval propagation."""
from analysis import *
from hashlib import sha256
def near(x,y):assert abs(float(x)-float(y))<1e-8,(x,y)
def raster():
    for r in read('signals'):
        t=int(r['cold']);e=int(r['expand_px']);d=int(r['drift_px']);m=r['model']
        for s in 'LR':
            q=C[s,t];a,b=interval(q,'out',e);c,f=interval(q,'back',e)
            def gen():
                for i,j in product(range(118-e,133+e),repeat=2):
                    if m=='common'and i!=j:continue
                    if m.startswith('hot_')and (i!=j or not q[m+'_lo']<=i<=q[m+'_hi']):continue
                    if m=='separate'and not (q['hot_out_lo']<=i<=q['hot_out_hi']and q['hot_back_lo']<=j<=q['hot_back_hi']):continue
                    if m in ('free','up','down')and (abs(j-i)>d or m=='up' and j<i or m=='down' and j>i):continue
                    yield 100*(j-f)/(i-a)
                    yield 100*(j-c)/(i-b)
            near(min(gen()),r[s+'_min']);near(max(gen()),r[s+'_max'])
    for r in read('binding'):
        for s in 'LR':
            k=r['window']
            near(1.25*(332-B[s][k+'_hi']),r[s+'_min'])
            near(100*(333-B[s][k+'_lo'])/79,r[s+'_max'])
def routes():
    for i,j,k in product(range(5),repeat=3):
        assert int(i!=k)+2*int(i==k and j!=i)<=int(i!=j)+int(j!=k)
    marg={}
    for s in 'AHC':
        v=[1067-int(r['t140'])for r in read('source/heights')if r['stage']==s and r['offset']=='0']
        marg[s]=[F(x,sum(v))for x in v]
    def overlap(s,t):return sum(min(i,j)for i,j in zip(marg[s],marg[t]))
    u,v,w=[1-overlap(*st)for st in ('AH','HC','AC')]
    for model,side in product(('least','full'),('none','max')):
        arr=[q for q in read('paths')if q['case']==model and q['end']==side]
        assert sum(F(q['mass']) for q in arr)==1 and all(F(q['mass'])>0 for q in arr)
        for s in 'AHC':
            for idx,expected in enumerate(marg[s],1):
                assert sum(F(q['mass'])for q in arr if int(q[s])==idx)==expected
        for st in ('AH','HC'):
            given={(r['first'],r['second']):F(r['mass'])for r in read('shared_pairs')if r['case']==model and r['step']==st}
            for i,j in product('12345',repeat=2):
                assert sum(F(q['mass'])for q in arr if q[st[0]]==i and q[st[1]]==j)==given.get((i,j),0)
        n=sum(F(q['mass'])for q in arr if q['A']!=q['H'])
        b=sum(F(q['mass'])for q in arr if q['C']!=q['H'])
        t=sum(F(q['mass'])for q in arr if q['A']==q['C'] and q['H']!=q['C'])
        assert u==n and b==(v if model=='least' else u+w)
        assert t==(0 if side=='none'else (u+b-w)/2)
    for r in read('boxes'):assert F(r['spare_exact'])>0
    for r in read('corners'):assert r['n']==r['least_zero']==r['full_zero']=='32768'
    for r in read('totals'):assert float(r['low'])>100
def rule():
    d=sorted((F(r['signal']),F(r['binding']),r['id'])for r in read('pairs'))
    def can(err,L,rad,omit=()):
        prev=None
        ends=sorted(set(t for x,y,i in d if i not in omit for t in (x-rad,x+rad)))
        for t,y in ((t,y)for t in ends for x,y,i in d if i not in omit and abs(x-t)<=rad):
            if prev is None:p,q=y-err,y+err
            else:
                p=max(y-err,p-L*(t-prev));q=min(y+err,q+L*(t-prev))
                if p>q:return False
            prev=t
        return True
    for r in read('calibration')+read('omissions'):
        err=F(r['minimax'])
        opt=(int(r['slope']),F(r.get('radius','0')),r.get('omit','').split('+'))
        assert can(err,*opt) and not can(err-F(1,100000),*opt)
    for r in read('targets'):
        q=F(r['min_slope'])
        assert can(F(r['maxerr']),q,0) and not can(F(r['maxerr']),q-F(1,10000),0)
    for L in (0,1,2,5,10):
        z=[q for q in read('fits')if int(q['slope'])==L and q['input']=='best_print']
        assert len(z)==len(d)
        for x,y,k in d:
            row=next(q for q in z if q['id']==k)
            assert abs(x-F(row['input_exact']))<=F(1,20)
            assert abs(y-F(row['value_exact']))<=F(row['maxerr_exact'])+(F(1,2) if y==100 else F(1,20))
        for r,s in combinations(z,2):
            assert abs(F(r['value_exact'])-F(s['value_exact']))<=L*abs(F(r['input_exact'])-F(s['input_exact']))
if __name__=='__main__':
    raster();routes();rule()
    print('Numerical checks passed.')
    f=root/'source/frozen.md'
    if f.exists():
        items=[line.strip().split('  ')for line in f.read_text(encoding='utf8').splitlines()if line.startswith('    ')]
        assert len(items)>=22
        for code,path in items:assert sha256((root/path).read_bytes()).hexdigest()==code,path
        print(len(items),'files match the stored hashes.')
