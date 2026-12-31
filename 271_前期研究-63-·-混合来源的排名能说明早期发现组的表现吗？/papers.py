"""Exhaustive stress test on paired means of 15 publications. No clinical outcomes."""
from rankmath import *
z=read('source/articles')
X=[F(int(r['X100']),int(r['n'])*100)for r in z]
Y=[F(int(r['Y100']),int(r['n'])*100)for r in z]
assert len(z)==15 and sum(int(v['n']) for v in z)==88
sx,sy,c=sums(X,Y)
print('means',sx,sy,c,coeff(X,Y),'effective',float(c/(4*A(15))))
out=[]
for d in range(2,16):
    results=[]
    u=0
    raw=1-(A(15)-F(c,4))/A(d)
    for ids in combinations(range(15),d):
        a,b,t=sums([X[i]for i in ids],[Y[i]for i in ids])
        assert 8*A(d)-2*t<=8*A(15)-2*c
        assert a+b-2*t<=sx+sy-2*c
        assert a+b+2*t<=sx+sy+2*c
        if a*b:
            results.append((t/sqrt(a*b),ids))
        else:u+=1
    m,I=min(results)
    assert raw<=0 or (m+1e-12>=raw and u==0)
    out.append(dict(d=d,sets=comb(15,d),undefined=u,
       negative=sum(v<0 for v,_ in results),zero=sum(v==0 for v,_ in results),
       positive=sum(v>0 for v,_ in results),min_r=m,max_r=max(results)[0],
       effective_bound=max(-1,raw),min_set=' '.join(z[i]['id']for i in I)))
    print(d,*list(out[-1].values())[1:6],round(m,5),round(float(raw),5))
save('papers',out)
assert sum(row['sets']for row in out)==32752
