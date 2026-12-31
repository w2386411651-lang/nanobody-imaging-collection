from series import *
def proof():
    zi=win(1)
    ed=[(-5,'A3a','A0a'),(-5,'U','A3b'),(25,'B7aD','B3aL'),(0,'B0aD','B7a'),(-5,'B3b','B0b')]
    out=[];v=F(1)
    for d,n,j in ed:
        a,b=zi[d][n][0],zi[d][j][1]
        v*=a/b
        out.append([d,n,j,float(a),float(b),float(a/b),str(a/b)])
    assert v>1
    print('Five inequalities',float(v))
    write('certificate','offset numerator denominator numerator_low denominator_high ratio exact',out)
    # Check that all five orderings hold throughout the rounding boxes, including the two possible observed maxima.
    assert q('A',3,'ratio',1)<1 and q('A',3,'ratio',-1)*400>200
    assert q('B',3,'ratio',1)<1 and q('B',7,'ratio',-1)*200>13
    assert 13*q('B',7,'ratio',1)<F('6.3')*q('B',3,'ratio',-1)
    # All three restricted pairs still have witnesses for every point in those boxes
    # if none of the pairwise orderings present can change. Check all of them below.
    zz=win(1);samples=[]
    for k in keys:
        a=[(day,v,n)for day in days for v,_,_,n in records(zz[0],k,day,'more')]
        for (t,x,l),(s,y,r)in combinations(a,2):
            if s==t:continue
            lo=q(k[0],t,'ratio',-1)*x/(q(k[0],s,'ratio',1)*y)
            hi=q(k[0],t,'ratio',1)*x/(q(k[0],s,'ratio',-1)*y)
            samples.append([k,l,r,float(lo),float(hi),int(lo<=1<=hi)])
    write('orders','key first second min max can_tie',samples)
    print('Unstable comparisons',[x for x in samples if x[-1]])
    # Green / purple components describe the ink, not a measured concentration.
    ink=[]
    for size,k,cut in product([1,2],['A0b','A3b','A7b','B0b','B3b','B7b'],[24,40,60]):
        s=[data[size,k,d,220,2]for d in offs[:9]]
        ink.append([size,k,cut,sum(v[0][2]>=cut for v in s),sum(v[0][4]>=cut for v in s),sum(any(x[4]>=cut for x in v[1:])for v in s)])
    write('colors','size panel cutoff top_green top_purple other_purple',ink)
    # Model the maximum in one panel as a lower unknown displayed level.
    tab=[]
    for level in map(F,['400','200','100','50','25','13','6.3','3.1']):
        for w in [1,4]:
            for mode in ['more','core']:
                m,_=graph(win(w),qdict(),None,mode,{'A3b':level})
                tab.append([str(level),w,mode,*test(m,days)])
    write('unknown','level padding mode status direction limit',tab)
def example():
    td=[0,1,2,3]
    A={}
    for k in keys:
        X={(i,j):F(1)if i==j else F(1,16)for i,j in product(td,repeat=2)}
        for i,j in ([(0,1),(3,2)]if k[0]=='A'else [(0,2),(3,1)]):
            X[i,j]=F(2)
            X[j,i]=F(1,3)
        A[k]=signedM(k,X)
    out=[]
    for group in combinations(td,3):
        z,b,v,g=solve(subset(A,group),group)
        assert z=='fits'
        for t in group:
            assert prod(g[k][t]**signed(k)for k in keys)==1
            out.append([name(group),t,*[str(g[k][t])for k in keys]])
    S={k:signedM(k,close(A[k],td)[0])for k in keys}
    assert all(prod(S[k][i,j]for k in keys)<=1 for i,j in permutations(td,2))
    assert all(S[k][0,d]*S[k][3,3-d]>=4 for k,d in zip(keys,[1,1,2,2]))
    write('four_dates','kept time Aa Ab Ba Bb',out)
if __name__=='__main__':proof();example()
