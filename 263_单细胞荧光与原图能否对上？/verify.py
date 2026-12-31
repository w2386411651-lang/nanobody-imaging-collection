from analysis import *
from hashlib import sha256
from decimal import Decimal
def checks():
    assert sum(int(x['triples']) for x in read('source/sheets'))==1080598 and not read('source/matches')
    assert len(read('published'))==120 and len(read('transform'))==480 and len(read('pair_tests'))==3240
    for g,ps in P.items():
        assert max(abs(t-tt) for t,m,s,l,h,e,tt in ps)<.03
        assert max(abs((l+h)/2-m) for t,m,s,l,h,e,tt in ps)<.003
    Z=[v for v in read('bounds') if v['fits_half']=='1']
    assert [v['case']for v in Z]==['C09','C13','T03']
    r=[x for x in read('source/gil')if x['group']=='S']
    def cell(i,k):return F(r[i]['s'+str(k)])-F(r[i]['bg'])
    q=cell(0,2)*cell(26,8)/(cell(26,2)*cell(0,8))
    assert 1.69362<float(q)<1.69363
    assert len(read('external_results'))==476
    for g,N in zip(['D1','D2','D3','D4','L9'],[18,18,13,14,4]):
        data=[r for r in read('source/external')if r['group']==g]
        z=[[Decimal(r['c'+str(i)])for r in data]for i in range(1,N+1)]
        for u in read('external_results'):
            if u['group']!=g:continue
            j=int(u['end']);k=int(u['width']);p=5 if g=='L9'else 8
            a=[];b=[]
            for idx,w in enumerate(z,1):
                if int(u['omit'])==idx:continue
                base={'mean':sum(w[:p])/p,'first':w[0],'as_printed':Decimal(1)}[u['baseline']]
                a.append((w[int(u['H'])-1]-base)/base*100)
                b.append((sum(w[j-k:j])/k-base)/base*100)
            G=100*(1-abs(sum(b)/sum(a)));J=100*(1-sum(map(abs,b))/sum(map(abs,a)))
            for key,val in [('G',G),('E',J),('gap',G-J)]:
                assert abs(Decimal(u[key])-val)<Decimal('1e-8'),(g,key,val,u)
            for t in (2,5,10):
                assert sum(abs(i)>t>=abs(v) for i,v in zip(a,b))==int(u['back'+str(t)])
            assert G-J<20
    # Independent determinant check, integrating only the three printed frames.
    t=[w for w in read('source/weights')if w['case']=='C01']
    assert [int(x['frame'])for x in t]==[1,6,27]
    M=[[F(0)for _ in range(10)]for _ in range(10)]
    for w in t:
        i=int(w['frame'])-1
        row=next(v for v in read('published')if v['group']=='S'and int(v['frame'])==i+1)
        a=F(row['mean'])-F('2.87929');s=F(row['sd'])+F('2.87929')
        for j,k in product(range(10),repeat=2):
            M[j][k]+=F(w['weight'])*cell(i,j+1)*cell(i,k+1)*(100*(j==k)-10-9*(s/a)**2)
    scale=lcm(*(x.denominator for y in M for x in y))
    B=[[int(u*scale) for u in y]for y in M]
    prev=1
    for t in range(10):
        pivot=B[t][t];assert pivot>0
        for j,k in product(range(t+1,10),repeat=2):
            B[j][k],rem=divmod(B[j][k]*pivot-B[t][k]*B[j][t],prev)
            assert not rem
        prev=pivot
    print('Checked all external contrasts, return counts, and ten exact leading minors')
if __name__=='__main__':
    checks()
    f=root/'source/frozen.md'
    if f.exists():
        items=[line.strip().split('  ')for line in f.read_text(encoding='utf8').splitlines()if line.startswith('    ')]
        assert len(items)>=30
        for code,path in items:assert sha256((root/path).read_bytes()).hexdigest()==code,path
        print(len(items),'files match the stored hashes.')
