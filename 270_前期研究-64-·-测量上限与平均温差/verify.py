"""Independent certificate checks using backward recursion and direct ranks."""
from pathlib import Path
from math import sqrt
from itertools import permutations,combinations,product,accumulate
import csv,hashlib
def read(name):
    with open(name+'.csv',encoding='utf8',newline='')as f:return list(csv.DictReader(f))
def close(x,y,tol=2e-8):
    assert abs(float(x)-float(y))<tol,(x,y)
def A(n):return n*(n*n-1)/12
def reverse(n,d,box):
    # Work backwards. k further selections must be made in positions 1..i.
    history=[10**15]*d+[0]
    t=175
    for low,high,count in reversed(box):
        coords=list(range(10*high,10*low-1,-1))
        old=[[v]*len(coords)for v in history]
        for _ in range(count):
            new=[]
            lb=max([0]+[b for a,b in [(126,707),(94,689),(90,685),(88,683)]if t>=a])
            ub=min([1000]+[b for a,b in [(88,685),(85,684)]if t<=a])
            cost=[104*(x-680)**2-23600*(x-680) if lb<=x<=ub else 10**15 for x in coords]
            for k in range(d+1):
                no=old[k]
                take=old[k+1] if k<d else [10**15]*len(coords)
                bonus=80*(n-d+1+2*k)*(2*t-n-1)
                opts=[v+min(p,q+40000*(x-680)-bonus)for x,v,p,q in zip(coords,cost,no,take)]
                new.append(list(accumulate(opts,min)))
            old=new
            t-=1
        history=[row[-1]for row in old]
    assert t==0
    return history[0]
def check_main():
    b=[(int(r['left']),int(r['right']),int(r['count'])) for r in read('source/hist')if r['endpoint']=='m1']
    summary=read('contrasts')
    assert len(summary)==18 and {(int(v['n']),int(v['d']))for v in summary}=={(n,d)for n in (173,174,175)for d in range(n-81,99)}
    for r in summary:
        n,d,h=[int(r[k]) for k in ('n','d','h')]
        assert n==d+h
        cost=reverse(n,d,b)
        assert cost==int(r['cost'])
        c=int(r['C_max'])
        assert c-1<.295*sqrt(A(n)*(A(n)-A(h)))<=c
        sx=11943.432
        x=(cost/400000+.59*(sx-68*175)-.026*(825318.297-136*sx+68**2*175+175/400)-.0008*c)/d+68
        y=(13706.299-95*81-sum([35,35,40,40,40,45][:98-d]))/d
        close(y-x,r['uncapped_upper'])
        assert y-x<-.0695
        close((13706.298-95*(81-h)-sum([85,80,80,80,80,80][:98-d])-11943.433+(175-n)*45)/n,r['full_lower'])
        assert float(r['full_lower'])>7.415
    m=read('retained')
    assert len(m)==1430
    assert min(float(t['lower'])for t in m if int(t['kept'])>=47)>0
    assert all(float(t['lower'])<=float(t['upper'])for t in m)
    print('18 backward certificates plus 1430 retention intervals checked')
def ordercheck():
    cnt=0
    # Verify the rearrangement formula with and without one omitted X.
    for n in range(2,7):
        for d in range(1,n):
            r=[2*i-n+1 for i in range(d)]+[d]*(n-d)
            for perm in permutations(range(n)):
                c=sum(r[a]*(2*i+1-n)for i,a in enumerate(perm))
                rows=[i+1 for i,j in enumerate(perm)if j<d]
                w=sum((n-d-1+2*j)*(2*i-n-1)for j,i in enumerate(rows,1))
                assert c>=-w
                # one unmatched item inserted before the last matched item
                ext=[i+int(i>=n)for i in rows]
                assert sum((n-d-1+2*j)*(2*i-n-1)for j,i in enumerate(ext,1))>=w
                cnt+=1
    print('rank bound checked on',cnt,'strict extensions')
def inputs():
    for r in read('source/splits'):
        n1,m1,s1,n2,m2,s2=[float(r[k])for k in ('n1','mean1','sd1','n2','mean2','sd2')]
        S=n1*m1+n2*m2
        q=S**2/(n1+n2)+(m1-m2)**2*n1*n2/(n1+n2)+(n1-1)*s1**2+(n2-1)*s2**2
        a,b=(11943.43213547,825318.296121697) if r['endpoint']=='m1' else(13706.29890487,1107614.59699018)
        close(S,a);close(q,b)
    for v in read('external'):
        m=v['study']
        b=[r for r in read('source/external')if r['study']==m]
        t=[float(r['y'])-float(r['x'])for r in b if r['y']]
        z=[95-float(r['x'])for r in b if not r['y']]
        if v['mode']=='twelve':z.pop(int(v['omit_NA'])-1)
        if v['mode']!='numeric':t+=z
        close(sum(t)/len(t),v['delta'])
        if len(t)>1:
            close((sum(t)-max(t))/(len(t)-1),v['omit_min'])
            close((sum(t)-min(t))/(len(t)-1),v['omit_max'])
    sc=read('stress')
    for k,lim in [('omitted',1),('rho_ceiling',.314),('upper_distinct',1),('bin_padding',.2)]:
        assert all((float(t['upper'])<0)==(float(t['value'])<=lim) for t in sc if t['test']==k)
    for r in read('feasible'):
        n,d,s=map(int,(r['n'],r['d'],r['adjacent_steps']))
        y=list(range(1,d+1))+[(n+d+1)/2]*(n-d)
        for i in range(n):
            count=min(n-i-1,s)
            y.insert(n-1-count,y.pop())
            s-=count
            if not s:break
        c=sum((v-(n+1)/2)*(j-(n-1)/2) for j,v in enumerate(y))
        close(c/sqrt(A(n)*(A(n)-A(n-d))),r['rho'])
    print('Inputs, external arithmetic, synthetic correlations and sensitivity limits checked.')
if __name__=='__main__':
    inputs()
    ordercheck()
    check_main()
    for line in Path('source/frozen.md').read_text(encoding='utf8').splitlines():
        if line.startswith('    '):
            key,name=line.strip().split('  ',1)
            assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==key,name
    print('PASS. Frozen inputs and result tables match.')
