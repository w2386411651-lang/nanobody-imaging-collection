"""Independent calculations using pair comparisons, no ranking packages."""
import hashlib, csv, math
from pathlib import Path
from fractions import Fraction
from itertools import permutations,combinations
def read(n):
    with open(n+'.csv',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def close(x,y):
    assert abs(float(x)-float(y))<6e-10,(x,y)
def corr(x,y):
    def r(z):
        return [sum((a>b)-(a<b)for b in z)for a in z]
    a,b=r(x),r(y)
    return sum(i*j for i,j in zip(a,b))/math.sqrt(sum(i*i for i in a)*sum(i*i for i in b))
def vals(s):return list(map(int,s.split()))
def witnesses():
    w=read('witness')
    for v in w:
        m,d=int(v['m']),int(v['d'])
        p=vals(v['synthetic_y_by_x'])
        assert sorted(p)==list(range(1,m+1))and 0<=m-d<=36
        r=corr(range(m),p)
        close(r,v['pooled'])
        assert abs(r-{'HAC':.82,'HIC':.63,'AC-SINS':.62}[v['metric']])<.005
        close(corr(range(d),p[:d]),v['subset'])
        e=124-d
        for k,new in [('all_reverse',list(range(0,-e,-1))),('all_opposite',list(range(1-e,1))),('all_same',list(range(m+1,m+1+e)))]:
            close(corr(range(124),p[:d]+new),v[k])
        assert int(v['D'])==sum(j-i for i,j in combinations(range(m),2)if p[i]>p[j])
    for v in read('tied_examples')+read('limit_example'):
        x,y=map(vals,[v['x'],v['y']])
        close(corr(x,y),v['pooled'])
        close(corr(x[:64],y[:64]),v['subset'])
        assert .815<corr(x,y)<.825 and corr(x[:64],y[:64])<0
    assert max(max(z.count(i)for i in z)for z in (x,y))==45
    print(len(w),'strict lists plus tied lists verified')
def cross_test():
    # For all orders and bipartitions, re-index both groups in X order.
    count=0
    for n in range(2,8):
        cuts=[]
        for mask in range(1,(1<<n)-1,2):
            a=[i for i in range(n) if mask>>i&1]
            b=[i for i in range(n) if not mask>>i&1]
            inside=[(i,j,s-r)for g in [a,b]for (r,i),(s,j)in combinations(enumerate(g),2)]
            ab=[(min(i,j),max(i,j)) for i in a for j in b]
            cap=[k+sum(sum(math.comb((k+i)//g,2)for i in range(g))for g in (len(a),len(b)))for k in range(len(ab)+1)]
            cuts.append((inside,ab,cap))
        for p in permutations(range(n)):
            total=sum(j-i for i,j in combinations(range(n),2)if p[i]<p[j])
            assert 2*total==sum((i+p[i]+1-n)**2 for i in range(n))
            for inside,ab,cap in cuts:
                k=sum(p[i]<p[j] for i,j in ab)
                sub=sum(h for i,j,h in inside if p[i]<p[j])
                assert total-sub>=cap[k]
                count+=1
    print(count,'permutation/partition checks')
def papers():
    z=read('source/articles')
    # Precompute pairwise signs on unreduced sums to avoid floats.
    n=len(z)
    def delta(k):
        a,b=[int(v[k]) for v in z],[int(v['n'])for v in z]
        return [[int(a[i]*b[j]>a[j]*b[i])-int(a[i]*b[j]<a[j]*b[i]) for j in range(n)]for i in range(n)]
    x,y=delta('X100'),delta('Y100')
    for v in read('papers'):
        d=int(v['d'])
        rv=[]
        for g in combinations(range(n),d):
            a=[sum(x[i][j]for j in g)for i in g]
            b=[sum(y[i][j]for j in g)for i in g]
            xx=sum(i*i for i in a)
            yy=sum(i*i for i in b)
            if xx*yy:rv.append(sum(i*j for i,j in zip(a,b))/math.sqrt(xx*yy))
        assert int(v['negative'])==sum(u<0 for u in rv)and int(v['positive'])==sum(u>0 for u in rv)
        assert int(v['undefined'])==math.comb(n,d)-len(rv)
        close(min(rv),v['min_r'])
        close(max(rv),v['max_r'])
    print('32752 literature subsets rechecked')
if __name__=='__main__':
    witnesses()
    cross_test()
    papers()
    for line in Path('source/frozen.md').read_text(encoding='utf8').splitlines():
        if line.startswith('    '):
            key,name=line.strip().split('  ',1)
            assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==key,name
    print('PASS. All frozen inputs and outputs matched.')
