"""Sharp lower bounds with replacements or cross-group transfers."""
from assignment import *
from functools import lru_cache
def match(x,y):
    x,y=sorted(x),sorted(y);n=len(x)
    @lru_cache(None)
    def best(i,j,t):
        if t==0:return 0
        if i<t or j<t:return INF
        return min(best(i-1,j,t),best(i,j-1,t),best(i-1,j-1,t-1)+abs(x[i-1]-y[j-1]))
    return [best(n,n,n-k) for k in range(n+1)]
def scale(wt):
    L=lcm(*map(len,G.values()))if wt=='papers' else 1
    return {k:(L//len(g)if wt=='papers'else 1) for k,g in G.items()}
def profile(wt):
    w=scale(wt);h=[0];target=0
    for label,g in G.items():
        x,y,z=[cents(g,k)for k in ('old','target','new')]
        c=match(x,y);v=w[label]
        target+=v*sum(abs(a-b)for a,b in zip(y,z))
        b=[INF]*(len(h)+len(x))
        for i,t in enumerate(h):
            for j,u in enumerate(c):b[i+j]=min(b[i+j],t+u*v)
        h=b
    return h,target,sum(w[k]*len(g)for k,g in G.items())*100
def graph(wt):
    w=scale(wt);R=sum(G.values(),[]);keys=[r['group']for r in R]
    x,y=cents(R,'old'),cents(R,'target')
    c=[[abs(a-b)*w[keys[j]]for j,b in enumerate(y)]for a in x]
    q=[[int(k!=s)for s in keys]for k in keys]
    return c,q
def optimum(c,q,s,ban=()):
    a,b=s.numerator,s.denominator
    matrix=[[v*b+a*z for v,z in zip(row,pr)]for row,pr in zip(c,q)]
    for i,j in ban:matrix[i][j]=INF
    ans=hungarian(matrix)
    if ans is None:return None
    v,p=ans
    cost=sum(c[i][j]for i,j in enumerate(p));n=sum(q[i][j]for i,j in enumerate(p))
    assert cost*b+a*n==v
    return n,cost,p
def cycles(wt):
    # A balanced directed flow of two or three transfers must be a single cycle.
    w=scale(wt);A={k:sorted(cents(g,'old'))for k,g in G.items()};Y={k:sorted(cents(g,'target'))for k,g in G.items()}
    def cost(k,x):return sum(abs(a-b)for a,b in zip(sorted(x),Y[k]))*w[k]
    base={k:cost(k,A[k]) for k in G};start=sum(base.values())
    delta={}
    for k,s in permutations(G,2):
        delta[k,s]=[[cost(s,A[s][:j]+[v]+A[s][j+1:])-base[s] for j in range(len(A[s]))] for v in A[k]]
    best2=min(delta[k,s][i][j]+delta[s,k][j][i] for k,s in combinations(G,2)for i in range(len(A[k]))for j in range(len(A[s])))
    best3=min(delta[k,s][i][j]+delta[s,r][j][l]+delta[r,k][l][i] for k,s,r in permutations(G,3)if k==min(k,s,r)for i in range(len(A[k]))for j in range(len(A[s]))for l in range(len(A[r])))
    return [start,start,start+min(0,best2),start+min(0,best2,best3)]
def run_limits():
    curves=[];duals=[]
    for wt,points in [('rows',((0,2),(2,4))),('papers',((0,3),))]:
        h,t,u=profile(wt);d=cycles(wt)
        assert d[0]==h[0]
        c,q=graph(wt)
        for low,high in points:
            x=optimum(c,q,F(10**12))[:2]
            y=optimum(c,q,F(0))[:2]
            while x[0]!=low or y[0]!=high:
                price=F(x[1]-y[1],y[0]-x[0])
                z=optimum(c,q,price)[:2]
                assert x[0]<z[0]<y[0]
                if z[0]<=low:x=z
                else:y=z
            price=F(x[1]-y[1],y[0]-x[0])
            p=optimum(c,q,price)
            assert x[1]+price*low==y[1]+price*high==p[1]+price*p[0]
            for budget in range(low,min(3,high)+1):
                lo=x[1]-price*(budget-low)
                assert lo<=d[budget]
                duals.append([wt,low,high,budget,x[1]/u,y[1]/u,float(price/u),float(lo/u),d[budget]/u,t/u])
                if budget==2:assert lo>t
        for name,curve in [('replace',h),('cross',d)]:
            assert all(a>=b for a,b in zip(curve,curve[1:]))
            for k,v in enumerate(curve):
                curves.append([wt,name,k,v,t,u,v/u,t/u,int(v<=t)])
            print(wt,name,next((i for i,v in enumerate(curve)if v<=t),'>3'),[round(x/u,5)for x in curve[:4]])
        assert optimum(c,q,F(0))[1]<=t
    write('limits','weight mode k minimum_units target_units denominator minimum target meets',curves)
    write('duals','weight low high k low_score high_score penalty bound feasible target',duals)
if __name__=='__main__':run_limits()
