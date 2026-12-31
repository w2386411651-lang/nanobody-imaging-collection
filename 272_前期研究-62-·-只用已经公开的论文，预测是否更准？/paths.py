"""Integer subset DP. Chronological order is encoded as 0,1,...,14."""
from common import *
R=10**12
def roundscore(a,b):
    return (a*R+b//2)//b
def edges(X,k):
    # Output is per-edge loss increase, rounded once to nearest 10^-12
    c=lcm(*(v.denominator for p in X for v in (p.x,p.y)))
    xy=[(int(p.x*c),int(p.y*c)) for p in X]
    N=len(X);T=1<<N
    graph=[{} for _ in range(T)]
    ctrl={i:[]for i in range(k,N)}
    for s in range(T-1):
        m=s.bit_count()
        if m>=k:
            a=[(x,y)for i,(x,y)in enumerate(xy) if s>>i&1]
            sx=sum(x for x,y in a);sy=sum(y for x,y in a)
            A=m*sum(x*x for x,y in a)-sx*sx
            B=m*sum(x*y for x,y in a)-sx*sy
            assert A>0
            low=min(x for x,y in a);high=max(x for x,y in a)
            den=(A*m*c)**2
        for i,(x,y) in enumerate(xy):
            if s>>i&1:continue
            if m<k:
                graph[s][i]=(0,0,0,0);continue
            e=(m*y-sy)*A;h=B*(m*x-sx)
            L=roundscore(h*h-2*h*e,den)
            G=L if low<=x<=high else 0
            slope=roundscore(-2*h*e,den)
            graph[s][i]=(L,G,slope,slope if low<=x<=high else 0)
            if i==m:
                ctrl[i].append((roundscore(e*e,den),roundscore((e-h)**2,den),L,G))
    return graph,ctrl

def score(graph,path,field=0,s=0):
    v=0
    for i in path:
        v+=graph[s][i][field];s|=1<<i
    return v

def dp(graph,N,k,fixed,field):
    # Sum of losses, squared sums, extrema, order attaining each, largest
    # derivative at zero. Fixed initial papers each count once.
    start=(1<<k)-1 if fixed else 0
    D={start:(1,0,0,0,0,(),(),0,())}
    for t in range(start+1,1<<N):
        if t&start!=start:continue
        n=total=sq=0
        mn=mx=der=None
        mask=t^start
        while mask:
            bit=mask&-mask;mask-=bit;i=bit.bit_length()-1
            s=t^bit
            q,b,d,l,h,p,r,j,w=D[s]
            cost=graph[s][i][field];slope=graph[s][i][field+2]
            n+=q;total+=b+q*cost;sq+=d+2*cost*b+cost*cost*q
            if mn is None or mn>l+cost:mn=l+cost;pm=p+(i,)
            if mx is None or mx<h+cost:mx=h+cost;px=r+(i,)
            if der is None or der<j+slope:der=j+slope;pd=w+(i,)
        D[t]=(n,total,sq,mn,mx,pm,px,der,pd)
    n,z,sq,l,h,p,q,j,w=D[(1<<N)-1]
    assert n==factorial(N-(k if fixed else 0))
    assert score(graph,p,field,start)==l and score(graph,q,field,start)==h
    assert score(graph,w,field+2,start)==j
    scale=R*(N-k)
    def code(p):return ' '.join(str(i+1) for i in p)
    return dict(pool='fixed' if fixed else 'all',rule=['line','gate'][field],
        count=n,avg=F(z,n*scale),sd=sqrt(F(n*sq-z*z,n*n*scale*scale)),low=F(l,scale),high=F(h,scale),
        max_derivative0=F(j,scale),argmin=code(p),argmax=code(q),arg_derivative=code(w))
def nearest(graph,N,k,fixed,field):
    # Shortest inversion distance to strictly opposite sign; interval checks
    # against the sum of maximum absolute rounding errors.
    start=(1<<k)-1 if fixed else 0
    original=score(graph,range(N),field)
    sign=1 if original>0 else -1
    err=(N-k)//2+1
    for d in range(1,N*(N-1)//2+1):
        states={(start,0):(0,())}
        for step in range(start.bit_count(),N):
            new={}
            for (s,v),(acc,p) in states.items():
                for i in graph[s]:
                    inc=(s>>(i+1)).bit_count()
                    u=s|(1<<i);b=v+inc
                    # Already-selected high ranks before all still-missing lower ranks.
                    unavoidable=sum(j for j in range(N) if u>>j&1)-step*(step+1)//2
                    if b+unavoidable>d:continue
                    val=acc+sign*graph[s][i][field]
                    if (u,b)not in new or val<new[u,b][0]:
                        new[u,b]=(val,p+(i,))
            states=new
        best,order=min(states.values())
        if best < -err:return d,sign*best/(R*(N-k)),' '.join(str(i+1)for i in order)
        assert best>err
    return None
def count_fixed(g,N,k):
    # Count both signs among all continuations of a fixed starting set.
    initial=(1<<k)-1;wins=[0,0];near=[0,0];m=N-k
    def rec(s,a,b):
        if s==(1<<N)-1:
            if a<0:wins[0]+=1
            if b<0:wins[1]+=1
            if abs(a)*2<=m:near[0]+=1
            if abs(b)*2<=m:near[1]+=1
            return
        for i,t in g[s].items():
            rec(s|1<<i,a+t[0],b+t[1])
    rec(initial,0,0)
    assert not any(near)
    return wins

def historical():
    N=len(MAIN);k=5
    g,c=edges(MAIN,k)
    t=R*(N-k)
    annual=[list(permutations(j for j,p in ps))for _,ps in groupby(enumerate(MAIN),key=lambda t:t[1].year)]
    yr=[]
    for q in product(*annual):
        path=sum(q,())
        yr.append(dict(order=' '.join(str(i+1)for i in path),line=score(g,path)/t,gate=score(g,path,1)/t))
    save('calendar',yr)
    print('calendar',len(yr),[tuple(f'{f(r[j]for r in yr):.6f}' for f in (min,max))for j in ('line','gate')],flush=True)
    out=[]
    for i,v in c.items():
        n=len(v);assert n==comb(N-1,i)
        m0,m1,h,u=[F(sum(w),R*n)for w in zip(*v)]
        his=g[(1<<i)-1][i][0]
        out.append(dict(id=MAIN[i].id,k=i,subsets=n,mse0=m0,mse1=m1,line=h,gate=u,
             prior=his/R,below=sum(w[2]<his for w in v),equal=sum(w[2]==his for w in v)))
    save('matched',out)
    print('matched',sum(r['subsets']for r in out),[fmt(avg(r[k] for r in out))for k in ('mse0','mse1','line','gate')],flush=True)
    rows=[]
    wins=count_fixed(g,N,k)
    for fixed in [True,False]:
        for f in [0,1]:
            r=dp(g,N,k,fixed,f)
            r['strict_better']=wins[f]if fixed else ''
            r['actual']=score(g,range(N),f)/t
            if float(r['low'])<0<float(r['high']):
                r['inversions'],r['alternative'],r['example']=nearest(g,N,k,fixed,f)
            else:r['inversions']=r['alternative']=r['example']=''
            print({x:fmt(y)if isinstance(y,F)else y for x,y in r.items()if not x.startswith('arg')},flush=True)
            rows.append(r)
    save('orders',rows)
if __name__=='__main__':historical()
