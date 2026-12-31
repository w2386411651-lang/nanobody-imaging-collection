"""Check exact transfer results by explicit leave-one-paper-out pairwise slopes."""
import hashlib
from proof import *
from sizes import calc,summary
def check(a,b,tol=1.e-7):
    assert abs(float(a)-float(b))<tol,(a,b)
def direct(z):
    a=[];b=[]
    for i,t in z.items():
        v=[u for k,u in z.items()if k!=i]
        den=sum((r.x-s.x)**2 for r,s in combinations(v,2))
        num=sum((r.x-s.x)*(r.y-s.y)for r,s in combinations(v,2))
        assert den>0
        a.append((t.y-mean(p.y for p in v))**2)
        b.append((t.y-mean(p.y+(t.x-p.x)*num/den for p in v))**2)
    return mean(a),mean(b),mean(b)-mean(a)
def check_all():
    assert len(D)==15 and sum(p.n for p in D.values())==88
    assert len(miss)==17 and sum(t[0]for t in miss.values())==191
    assert sorted(Counter(G.values()).values())==[1,1,13] and G==clusters(2)==clusters(1,'shared_names')
    for tag,z in variants().items():
        q=direct(z)
        assert q==metrics(z) and q[2]==risk(z)
        a=next(r for r in read('results')if (r['mode'],r['split'],r['rule'])==(tag,'paper','between'))
        check(a['MSE'],q[1]);check(a['deltaMSE'],q[2])
    check(cor(decomp(D)[2]),0.32468537003608)
    check(spearman(D),.29695885509839)
    q=direct(D);check(q[2],.123665167923)
    assert sum(direct(without(D,j))[2]<0 for j in D)==5
    A=quad(lambda x:direct(partial(x))[-1])
    assert A[0]>0 and A[1]>0 and poly(A,100)<0
    for t in [0,3,26,50,85,100,125]:assert poly(A,F(t))==direct(partial(F(t)))[-1]
    for restore in [False,True]:
        a,b=[assemble(F(t),restore)for t in (-16,16)]
        assert sum(t.n for t in a.values())==279
        assert all(a[k]==b[k]==D[k]for k in D if k not in miss)
        assert all(a[k].x==b[k].x and a[k].xx==b[k].xx for k in a)
        assert Counter((p.y,p.n)for p in a.values())==Counter((p.y,p.n)for p in b.values())
        for weighted in (False,True):
            u,v=decomp(a,weighted),decomp(b,weighted)
            assert u==v
            assert assoc(a,weighted)==(*u[:2],*u[4 if weighted else 2])
        assert direct(a)==metrics(a) and direct(b)==metrics(b)
        assert direct(a)[2]>0>direct(b)[2]
        for k in H:assert k in miss and k not in D and 0<a[k].y<100
    t=calc()
    for r in read('source/subsampling_check'):check(r['delta'],summary(t,'draw'+r['size'])[2])
    assert summary(t,'mixed')[2]<0<summary(t,'actual')[2]
    for r in read('matched_summary'):check(r['delta'],summary(t,r['test'])[2])
    for r in read('external'):
        if r['rule']=='between':
            z=variants()[r['train']]
            x,y,v,*_=decomp(z)
            check(r['fitted'],y+v[1]*(Ext[r['test']].x-x)/v[0])
    if Path('SHA256SUMS.txt').exists():
        for line in Path('SHA256SUMS.txt').read_text(encoding='utf8').splitlines():
            h,k=line.split('  ',1)
            assert hashlib.sha256(Path(k).read_bytes()).hexdigest()==h,k
    print('PASS: direct pairwise OLS, exact PRESS, groups, subset moments, equal summaries, opposite signs and available digests.')
if __name__=='__main__':check_all()
