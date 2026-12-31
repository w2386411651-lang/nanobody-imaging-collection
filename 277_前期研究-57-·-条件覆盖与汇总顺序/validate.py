"""Second computation via high precision decimals and exact counterexamples."""
from base import *
from decimal import getcontext
from random import Random
from edges import cert,synthetic,positive,val
from statistics import pstdev
from hashlib import sha256
D=Decimal
getcontext().prec=55
def close(x,y):
    x,y=map(lambda v:D(str(v)),(x,y))
    assert abs(x-y)<=max(abs(x),abs(y))*D('2e-11')+D('1e-26'),(x,y)
def checksum():
    f=Path('SHA256SUMS.txt')
    if f.exists():
        for line in f.read_text(encoding='utf8').splitlines():
            h,t=line.split('  ',1)
            assert sha256(Path(t).read_bytes()).hexdigest()==h,t
def independent(records,weights):
    s=sum(weights)
    def mu(seq):return sum(v*w for v,w in zip(seq,weights,strict=True))/s
    def gm(seq):return mu(v.ln() for v in seq).exp()
    x,y,z=zip(*records)
    q=[b/a for a,b in zip(x,y)]
    return [gm(z),mu(z),mu(y)/mu(x),gm(q),mu(q)]
data={}
for row in inp('source/visible')+inp('source/tag'):
    data.setdefault(row['panel'],[]).append(tuple(D(row[t])for t in 'XYZ'))
def means(c,w):return independent(data[c],w)
def checkrow(a,b,x):
    for k,m,v in zip('G R P Gq Rq'.split(),a,b):close(m/v,x[k])
allrows=inp('rates')
assert len(allrows)==152
for x in allrows:
    if x['rule']=='all':
        a,b=x['pair'];checkrow(means(a,[1]*len(data[a])),means(b,[1]*len(data[b])),x)
    if x['rule']=='delete_all':
        a,b=x['pair'];out=[]
        for c in (a,b):
            r=data[c][:]
            if x['id'][0]==c:
                j={'E':[3,4,5,6,7,8],'H':[12,13,14,15,16],'A':[5,9,13,19],'B':[26,30,34],'C':[40,44,48]}[c].index(int(x['id'][1:]))
                del r[j]
            out.append(independent(r,[1]*len(r)))
        checkrow(*out,x)
def shared(p):
    return means('E',[1-p]*2+[p]*2+[0]*2),means('H',[3*p]*2+[2*(1-p)]*3)
for row in inp('path'):checkrow(*shared(D(row['p'])),row)
for row in inp('crossings'):
    if row['method']=='layerP':continue
    j='G R P Gq Rq'.split().index(row['method'])
    a,b=shared(D(row['p_at_100']))
    close(a[j]/b[j],100)
for z in inp('sd_check'):
    if z['column']=='L':
        r=[t[2]for b in z['set']for t in data[b]]
        close(pstdev(r),z['pop_entries'])
        if z['set']=='A':r.append(sum(r)/4)
        close(pstdev(r),z['cacheSD'])
# All six pairs, directly normalized in nM.
d={}
for r in inp('source/cao'):
    d.setdefault(r['panel'],{})[r['layer']]=D(r['value'])*(1000 if r['unit']=='µM'else 1)
for q in inp('cao_pairs'):
    a,b=d[q['left']],d[q['right']]
    keys=a.keys()&b.keys()
    for p,L,R in [('all',list(a.values()),list(b.values())),('match',[a[k]for k in keys],[b[k]for k in keys])]:
        close(sum(L)*len(R)/(sum(R)*len(L)),q[p+'_Rratio'])
        close((math.prod(L)**(1/D(len(L))))/(math.prod(R)**(1/D(len(R)))),q[p+'_Gratio'])
    assert (max(a.values())<min(b.values()))==(q['reversal']=='0')
    close(min(a[k]/b[k]for k in keys),q['common_lo'])
    close(max(a[k]/b[k]for k in keys),q['common_hi'])
# Verify TV lower envelopes by LP vertex checks on the two-label square and all residual atoms.
for z in inp('sharp'):
    e=F(z['delta'])
    x,y,h=[F(j,10)-e for j in [7,15,24]]
    r,s,t=[F(j,10)+e for j in [10,20,28]]
    for tau in [F(j,20) for j in range(21)]:
        corners=[(0,0),(tau,0),(0,tau),(1,1),(1,1-tau),(1-tau,1)]
        assert min((y-h)*p+h-(r-s)*q-s for p,q in corners)==h-s-F(9,10)*tau
        assert min((1-tau)*(a-b)+tau*(i-j)for a,b in [(y,r),(h,s)]for i in [x,y,h]for j in [r,s,t])==h-s-F(5,2)*tau
    for col in ('Rfirst','Rlast','Gfirst','Glast','Rtv2','Rtv4','Gtv2','Gtv4'):
        p=float(z[col]);a=e if 'last' not in col else -e
        l,m,h=[float(F(j,10)-a)for j in [7,15,24]]
        r,s,t=[float(F(j,10)+a)for j in [10,20,28]]
        if 'tv2'in col:V=[(p,m,s),(1-p,h,s)]
        elif 'tv4'in col:V=[(p,l,t),(1-p,h,s)]
        else:V=[((1-p)/2,m,r),((1-p)/2,h,s),(p,l,t)]
        f=math.log if col[0]=='G'else float
        assert abs(sum(w*(f(i)-f(j))for w,i,j in V))<1e-10
# Test a mixed-sign and tangency case. Direct check of synthetic optimum.
assert positive(1,-2,1)and not positive(1,-3,1)and not positive(0,-1,1)
assert cert(synthetic(),F(423,400),True)and not cert(synthetic(),F(105749,100000),True)
rng=Random(721)
from edges import check
for j in range(16):
    Z=[tuple(F(rng.randint(1,25))for k in range(4))for i in range(3+j%4)]
    q=check(Z)
    for _ in range(80):
        W=[rng.randint(1,30)for i in Z]
        v=val([sum(x*w for x,w in zip(col,W))for col in zip(*Z)])
        assert q[3]<=v<=q[6]
q=inp('signal_counts')
assert sum(int(z['selections'])for z in q)==531441
assert sum(int(z['sum'])*int(z['selections'])for z in q)==F(-40,9)*6*9**6
assert [int(z['greater'])+int(z['same'])+int(z['lower'])for z in inp('signal')]==[9]*6
checksum()
print('PASS: source summaries, all pairs, 101 weights, 25 deletions, 24 thresholds, 1280 synthetic checks, file integrity if supplied')
