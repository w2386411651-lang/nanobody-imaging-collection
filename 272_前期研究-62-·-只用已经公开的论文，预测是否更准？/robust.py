"""Independent exact rational DP over histories with the first five fixed."""
from common import *
def variant(key):
    def change(p):
        if key=='dedup' and p.id=='P02':return replace(p,n=15,x=F(115870,1500),y=F(98510,1500))
        if key=='full' and p.id=='P02':return replace(p,n=16,x=F(123840,1600),y=F(107840,1600))
        if key=='missing'and p.id=='P10':return replace(p,n=7,x=F(447,7),y=F(10))
        return p
    return [change(p)for p in MAIN]
def inc(key,p):
    if key=='missing':return F(500,7)if p.id=='P10'else 0
    return F(5)if p.id=='P15'else 0

def graph(key,recovery=F(85)):
    X=[replace(p,y=recovery)if p.id=='P15'else p for p in variant(key)]
    g={}
    for mask in range(1023):
        T=X[:5]+[p for i,p in enumerate(X[5:]) if mask>>i&1]
        m=len(T)
        x=avg(p.x for p in T);y=avg(p.y for p in T);dy=avg(inc(key,p)for p in T)
        S=sum((p.x-x)**2 for p in T)
        b=sum((p.x-x)*p.y for p in T)/S
        db=sum((p.x-x)*inc(key,p)for p in T)/S
        for i,p in enumerate(X[5:]):
            if mask>>i&1:continue
            e=p.y-y;de=inc(key,p)-dy
            h=b*(p.x-x);dh=db*(p.x-x)
            # F(u)=c+lin*u+quad*u^2 for 0<=u<=1
            c=h*h-2*h*e;lin=2*(h*dh-h*de-dh*e);quad=dh*dh-2*dh*de
            g[mask,i]=(c/10,(c+lin/2)/10,(c+lin+quad)/10)
    return g
def best(g,j,fn):
    a=[(F(0),())]
    for mask in range(1,1024):
        def cand(i):
            s=mask^(1<<i);v,p=a[s]
            return v+g[s,i][j],p+(i,)
        a.append(fn(cand(i) for i in range(10)if mask>>i&1))
    return a[-1]
def vals(g,p):
    s=0;z=[F(0)]*3
    for i in p:
        z=[a+b for a,b in zip(z,g[s,i])];s|=1<<i
    return z
def fit_path(P,idx):
    T=P[:5];z=[]
    for i in idx:
        a=fold(P[5+i],T);T=T+[a.p];z.append(a)
    return z
def interval(b):
    l,m,h=b;A=h-2*m+l;B=2*(m-l)
    opts=[(l,F(0)),(h,F(1))]
    if A and 0 < -B/(2*A)<1:
        v=-B/(2*A);opts.append((l+B*v+A*v*v,v))
    return min(opts),max(opts)
def describe(key):
    g=graph(key)
    L=[best(g,i,min)for i in range(3)];H=[best(g,i,max)for i in range(3)]
    c=vals(g,range(10));(l,_),(h,_)=interval(c)
    lo,u,p=min((*interval(vals(g,p))[0],p) for _,p in L)
    hi,v,r=max((*interval(vals(g,p))[1],p) for _,p in H)
    def score(u,p):
        P=[replace(w,y=w.y+u*inc(key,w))for w in variant(key)]
        return avg(t.diff for t in fit_path(P,p))
    assert lo==score(u,p) and hi==score(v,r)
    code=lambda p:' '.join(str(6+i)for i in p)
    row=dict(test=key,chron_min=l,chron_max=h,lower=min(L)[0],attained_min=lo,u_min=u,
             attained_max=hi,u_max=v,upper=max(H)[0],lo0=L[0][0],loMidCoef=L[1][0],lo1=L[2][0],
             hi0=H[0][0],hiMidCoef=H[1][0],hi1=H[2][0],path_min=code(p),path_max=code(r))
    print(key,[fmt(t)for t in list(row.values())[1:9]],flush=True)
    return row

def mix():
    arr=[]
    for r in read('orders'):
        if r['pool']!='fixed':continue
        for k in ('argmin','argmax','arg_derivative','example'):
            if not r[k]:continue
            z=fit_path(MAIN,[int(w)-6 for w in r[k].split()])
            row=dict(kind=r['rule']+'_'+k,path=r[k])
            for t,tag in ((True,'in'),(False,'out')):
                H=[v for v in z if v.inside==t]
                row['n_'+tag]=len(H)
                row['A_'+tag]=sum(v.h*v.h for v in H)/10
                row['linear_'+tag]=-2*sum(v.e*v.h for v in H)/10
            arr.append(row)
    save('mix',arr)
if __name__=='__main__':
    save('robust',[describe(k) for k in ['raw','dedup','full','missing']])
    mix()
