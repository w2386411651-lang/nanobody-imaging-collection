"""A fixed-mean, bounded diagnostic for center aggregation. See methods.md."""
from base import *
from math import prod
def mean(a):return sum(a)/len(a)
def shape(n):
    return [F(1)]*(n//2)+[F(3,2)]*(n%2)+[F(2)]*(n//2)
def gm_interval(q):
    n=len(q);p=prod(q);l=min(q);h=max(q)
    for _ in range(115):
        m=(l+h)/2
        if m**n<=p:l=m
        else:h=m
    assert l**n<=p<=h**n
    return l,h
def probe(x,y):
    """All inputs exact positive rationals. Stable ties by original index.
    Returns the synthetic y' column, scale, and recovery multiplier."""
    n=len(x);assert n>=2 and min(x+y)>0 and len(y)==n
    q=[b/a for a,b in zip(x,y)]
    L=mean(q);scale=L/(1000*max(q))
    h=[0]*n
    for i,r in zip(sorted(range(n),key=x.__getitem__),shape(n)):h[i]=r
    yy=[L*t*a+scale*b for t,a,b in zip(h,x,y)]
    assert [(b-L*t*a)/scale for t,a,b in zip(h,x,yy)]==y
    return yy,L,scale
def centers(x,y):
    q=[b/a for a,b in zip(x,y)]
    g,G=gm_interval(q)
    return sum(y)/sum(x),mean(q),g,G
def margins(r,w):
    n=int(r['n']);j=n-1
    t=n if r['block']=='E' else 1
    (a,A),(b,B),(c,C),(u,U),(v,V),(z,Z)=box(r,w)
    L,s=parse(r['Z']);_,step=parse(r['w'])
    rt=root(F(t))[1];m=u/A/rt
    free=m*root(F(j,2*n))[0]
    fixed=m/2
    # Lower bound for all deletions, normalized by full b. t accounts for SD reporting.
    D=max(0,(c*u)**2+(a*z)**2-V*V)
    if n==2:
        loo=F(0);allgap=u*z/(t*B)
    else:
        norm=root(F(t,j)*(C*U+A*Z+V)**2+(F(2*t,j*(n-2))*A*C)**2)[1]
        allgap=loo=F(n,j*j)*D/norm/B
    # Adding the same L to every ratio: only distinguishes zero-covariance P0 from R via w.
    sh=(c+L)*u/A-Z
    return free,fixed,fixed*L/s,loo,allgap,sh/step
def dec(x):
    return str((x*10**9).__floor__()/10**9)
def run():
    rows=[]
    raw={(t,r['row']):r for t in ['reported','external']for r in inp('source/'+t)}
    for z in inp('comparison'):
        r=raw[z['table'],z['row']]
        n=int(r['n']);w=F(z['width']);L,d=parse(r['Z'])
        a,b,steps,lo,h,s=margins(r,w)
        # G bound independent of actual distribution of x or y. Compare powers.
        assert prod(shape(n))*F(1001,1000)**n < F(1444,1000)**n
        uniform=b/(1+2*(n-1)*b)
        assert int(z['count'])<2 or uniform>F(15,1000)
        assert b>F(15,10000)
        flags=[int(steps>4*w*step)for step in (10,1,F(1,10))]
        rows.append([z['table'],z['row'],z['width'],n,z['compatible'],*map(dec,(a,b,steps,lo,h,s)),*flags,int(steps>F(1,2)),int(s>F(1,2)),dec(uniform)])
    put('guarantees','table row width n options unrestricted fixed gap_steps deletion_only with_full error_steps coarse direct finer once shift_error fixed_uniform',rows)
    for w in ('1/2','1'):
        allr=[r for r in rows if r[2]==w]
        for name,z in [('PR',[r for r in allr if 'PR' in r[4]]),('ambiguous',[r for r in allr if len(r[4])>1 and r[4]!='none']),('all',allr)]:
            print(w,name,len(z),'uniform',min(float(r[-1])for r in z),'fixed min',min(float(x[6])for x in z),'record',min(z,key=lambda a:float(a[6]))[:5], 'flags',[sum(r[k]for r in z)for k in range(11,16)],'deletions positive',sum(float(r[8])>0 for r in z),'full plus del',sum(float(r[9])>0 for r in z))
if __name__=='__main__':run()
