"""Diagnostics; permutations are descriptive, not independent-laboratory p-values."""
from proof import *
import random,hashlib
def fast(x,y):
    n=len(x);xm=fsum(x)/n;ym=fsum(y)/n
    a=[v-xm for v in x];b=[v-ym for v in y]
    u=fsum(v*v for v in a);v=fsum(i*j for i,j in zip(a,b));w=fsum(t*t for t in b)
    r=v/sqrt(u*w)
    d=fsum(((j-v/u*i)/(1.-1./n-i*i/u))**2 for i,j in zip(a,b))/n-w/n*(n/(n-1))**2
    return r,d
def vectors(z):return [float(p.x)for p in z.values()],[float(p.y)for p in z.values()]
def study():
    out=[]
    for m,seed in [('main',12629),('three',12630)]:
        x,y=vectors(variants()[m])
        r,d=fast(x,y)
        gen=random.Random(seed);a=b=c=0
        for _ in range(20000):
            gen.shuffle(y);r1,d1=fast(x,y)
            a+=abs(r1)>=abs(r)-1.e-10;b+=d1<=d+1.e-10;c+=d1<=0
        out.append([m,seed,20000,r,d,a,b,c])
    write('shuffle','mode seed runs r deltaMSE abs_r_or_more delta_or_lower any_gain',out)
    x,y=vectors(variants()['three']);r,d=fast(x,y)
    other=[fast(*vectors({k:D[k]for k in t}))for t in combinations(D,9)]
    m=[len(other),sum(a>=r-1.e-10 for a,b in other),sum(b<=d+1e-10 for a,b in other),sum(a>=r-1e-10 and b<=d+1e-10 for a,b in other),sum(b<0 for a,b in other)]
    write('subsets','count r_at_least delta_at_most both improve',[m])
    print('diagnostics',out,m)
    q=D['P11']
    assert q.y==80 and q.yy==6400
    z=D|{'P11':replace(q,q.y-F(11,200))}
    print('rounded shift',float(metrics(z)[2]))
    assert metrics(z)[2]<0
if __name__=='__main__':study()
