"""Second computational route: brute force checks on discrete and continuous results."""
from bounds import *
import hashlib,random
def close(x,y):assert abs(x-y)<1e-8,(x,y)
def direct(p,s):
    z=[y-s*x for x,y in p]
    return mean(abs(y-med(z[:i]+z[i+1:]))for i,y in enumerate(z))
def check():
    rng=random.Random(811347)
    for n in [4,5,12,15,38,39,40]:
        for _ in range(24):
            z=rng.choices(range(9),k=n)
            close(sum(parts(z)),direct([(0,y)for y in z],0))
    deltas=[.02287094963,.02820227009,.04648732929,.00055674786]
    for j,target in zip('ABCD',deltas):
        d=samples(j);p=point(d)
        assert len(p)==39 and len(samples(j,'restore'))==40
        close(direct(p,1)-direct(p,0),target)
        for mode in ['main','labels']:
            u=samples(j,mode);q=point(u)
            for i in ['none',*u]:
                z=[v for k,v in zip(u,q)if k!=i]
                a=curve(z);b=direct(z,0.)
                for s in [0.,.5,1.,rng.random(),rng.random(),a[0][a[1].index(min(a[1]))]]:
                    close(interp(a,s),direct(z,s)-b)
                if i=='none':
                    for s in a[0]:close(interp(a,s),direct(z,s)-b)
            for e in [.5,1,2]:
                D=interval(u,e);pl,pu=pairs(D)
                for s in [1,.5,.25]:
                    l,r,*_=bound(D,s)
                    for t in range(20):
                        draw=lambda a,b:rng.choice([a,b,rng.uniform(a,b)])
                        v=[(draw(a,b),draw(c if c!=-inf else -60,d))for a,b,c,d in D]
                        value=direct(v,s)-direct(v,0)
                        assert l-1.e-10<=value<=r+1.e-10
                        if s==1:
                            g=mean(abs(y-b-x+a)-abs(y-b)for (x,y),(a,b)in combinations(v,2))
                            assert pl-1.e-10<=g<=pu+1.e-10
        for i in range(39):
            z=p[:i]+p[i+1:]
            def cost(s):
                r=[y-s*x for x,y in z];m=med(r)
                return sum(abs(a-m)for a in r)
            close(cost(lad(z)),min(cost(b)for b in slopes(z)))
    for row in read('constructed'):
        j=row['series'];m=row['mode'];d=samples(j,m)
        lines=[k for k in read('scenarios')if (k['series'],k['mode'],k['px'])==(j,m,row['px'])]
        assert len(lines)==39 and set(d)=={k['id']for k in lines}
        v=[]
        for r in lines:
            x,y,a,b=d[r['id']];u,w=float(r['dx_px']),float(r['dy_px'])
            assert max(abs(u),abs(w))<=float(row['px'])
            v.append((log(x+u*a),log(y+w*b)))
        close(direct(v,1)-direct(v,0),float(row['attained']))
        if row['px']=='2' or m=='labels':assert float(row['attained'])<0
    for j in 'AB':
        u=[r for r in read('bounds')if r['series']==j and r['mode']=='main'and r['s']=='1']
        assert float(next(r['lower']for r in u if r['px']=='1'))>0 and all(float(r['pair_low'])>0 for r in u)
    for m in ['main','labels']:
        t=[r for r in read('better')if r['mode']==m and r['columns']=='AB' and r['every_deletion']=='1']
        assert len(t)==1 and t[0]['from_s']=='nan'
    assert len([t for t in read('witnesses')if t['mode']=='main'and t['columns']=='B'])==19
    if Path('SHA256SUMS.txt').exists():
        for row in Path('SHA256SUMS.txt').read_text(encoding='utf8').splitlines():
            h,k=row.split('  ',1);assert hashlib.sha256(Path(k).read_bytes()).hexdigest()==h,k
    print('PASS: medians, slopes, holdouts, knots, interval checks, witnesses and available file digests')
if __name__=='__main__':check()
