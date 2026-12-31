"""Sharp extrema over all refinements of the paper partition. No partition is exported."""
from analysis import *
INF=10**35

def hungarian(c):
    n=len(c);u=[0]*(n+1);v=u[:];p=u[:];prev=u[:]
    for i in range(1,n+1):
        p[0]=i;j=0;low=[INF]*(n+1);used=[False]*(n+1)
        while True:
            used[j]=True;k=p[j];d=INF
            for a in range(1,n+1):
                if used[a]:continue
                b=c[k-1][a-1]-u[k]-v[a]
                if b<low[a]:low[a]=b;prev[a]=j
                if low[a]<d:d=low[a];h=a
            if d>=INF//2:return None
            for a in range(n+1):
                if used[a]:u[p[a]]+=d;v[a]-=d
                else:low[a]-=d
            j=h
            if p[j]==0:break
        while j:
            k=prev[j];p[j]=p[k];j=k
    perm=[-1]*n
    for j,i in enumerate(p[1:]):perm[i-1]=j
    assert sorted(perm)==list(range(n))
    assert -v[0]==sum(c[i][j]for i,j in enumerate(perm))==sum(u[1:])+sum(v[1:])
    assert all(u[i+1]+v[j+1]<=k for i,r in enumerate(c)for j,k in enumerate(r))
    return -v[0],perm

paths=list(permutations(range(4)))
def neighbor(s):
    return sum(1<<k for k in s[:s.index(2)])
keys=Counter(neighbor(x)for x in paths)
def local_costs(d,p):
    u=[i for i,q in enumerate(d['paper'])if q==p]
    n=len(u);N=1<<n
    base={k:[0]*N for k in keys};relax={k:[0,0]for k in keys}
    y=[d['Y'][i]for i in u]
    for tie,(a,b) in enumerate(d['r']):
        arr=[tuple(u.index(i) for i in o if i in u)for o in [a,b]]
        positions=[[k for k,i in enumerate(o)if i in u]for o in [a,b]]
        for key in keys:
            v=[d['v'][key&1][j]for j in positions[(key>>1)&1]]
            x,z=[[v[s.index(i)]for i in range(n)]for s in arr]
            C=[[abs(x[i]-y[j if key&8 else i])-abs(z[j]-y[j if key&8 else i])for j in range(n)]for i in range(n)]
            relax[key][0]+=hungarian(C)[0]
            relax[key][1]-=hungarian([[-v for v in t]for t in C])[0]
            assert sum(C[i][j] for i,j in zip(*arr))==0
            cache=base[key]
            for mask in range(1,N):
                left=[i for i in arr[0]if mask>>i&1]
                right=[i for i in arr[1]if mask>>i&1]
                cache[mask]+=sum(C[i][j]for i,j in zip(left,right))
    base[-1]=[sum(z[i]*keys[k]for k,z in base.items())for i in range(N)]
    relax[-1]=[sum(keys[k]*v[i]for k,v in relax.items())for i in [0,1]]
    return u,base,relax
def parts(n):
    if n==0:yield ();return
    for q in parts(n-1):
        v=1<<(n-1)
        yield q+(v,)
        for i in range(len(q)):yield q[:i]+(q[i]|v,)+q[i+1:]
def solve(g,relax):
    # mask sum on a subset. Complementary pairs also give the best binary split.
    n=len(g).bit_length()-1;end=len(g)-1
    assert g[end]==0
    a=min(range(1<<(n-1)),key=lambda i:g[i]+g[end^i])
    b=max(range(1<<(n-1)),key=lambda i:g[i]+g[end^i])
    l=g[a]+g[end^a];r=g[b]+g[end^b]
    if (l,r)==tuple(relax):
        return [l,r,l,r],[[i for i in [k,end^k] if i]for k in [a,b]]
    lo=g.copy();hi=g.copy();pl=list(range(len(g)));ph=pl.copy()
    for t in range(1,len(g)):
        # select the block containing the highest numbered member.
        rest=t^(1<<(t.bit_length()-1));j=rest
        low=high=g[t];sl=sh=t
        while j:
            k=t^j;w=g[k]
            x=w+lo[j];z=w+hi[j]
            if x<low:low=x;sl=k
            if z>high:high=z;sh=k
            j=(j-1)&rest
        lo[t]=low;hi[t]=high;pl[t]=sl;ph[t]=sh
    def route(p):
        t=end;q=[]
        while t:q.append(p[t]);t^=p[t]
        return q
    assert relax[0]<=lo[-1]<=l<=0<=r<=hi[-1]<=relax[1]
    if n<=8:
        v=[sum(g[s]for s in group)for group in parts(n)]
        assert (min(v),max(v))==(lo[-1],hi[-1])
    return [l,r,lo[-1],hi[-1]],[route(pl),route(ph)]
def run():
    d=part(E);paps=sorted(set(d['paper']))
    results=[];totals=[];plans={};values={}
    for p in paps:
        u,base,limits=local_costs(d,p)
        record=[]
        for k,g in base.items():
            num=(24 if k==-1 else 1)*len(d['r'])
            name='avg'if k==-1 else ''.join(str((k>>i)&1)for i in [0,1,3])
            ans,ways=solve(g,limits[k]);z=ans+limits[k]
            for t,opt in enumerate(ways):
                assert sum(g[h]for h in opt)==ans[t+2]
                v=plans.setdefault((k,t),['']*len(E))
                for j,mask in enumerate(opt):
                    for h,i in enumerate(u):
                        if mask>>h&1:v[i]=str(j)
            record.append((k,z))
            values[p,k]=z
            results.append([p,name,len(u),num,*z])
        print('Verified group',p,len(u),flush=True)
    labels='binary_min binary_max any_min any_max relaxed_min relaxed_max'
    write('by_paper','paper VPR n factor '+labels,results)
    for k in [-1]+sorted(keys):
        num=(24 if k==-1 else 1)*len(d['r'])
        name='avg'if k==-1 else ''.join(str((k>>i)&1)for i in [0,1,3])
        # Directly replay the attained optima through all hybrid tables.
        check=[]
        for t in (0,1):
            h=indexed(d['paper']);c=indexed(list(zip(h,plans[k,t])))
            assert all(plans[k,t])
            q=[0,0]
            for o in d['r']:
                for j,v in enumerate(zip(*score(d,h,c,o))):
                    q[j]+=sum(u[2]for _,u in effects(v))if k==-1 else v[k]-v[k|4]
            check.append(q)
        for j,wt in enumerate(['rows','papers']):
            vals=[sum(values[p,k][a]*(1 if j==0 else d['w'][d['paper'].index(p)])for p in paps)for a in range(6)]
            assert [v[j]for v in check]==vals[2:4]
            totals.append([wt,name,num//len(d['r'])if k==-1 else keys[k],gain(d)[j]/d['den'][j],*[v/num/d['den'][j]for v in vals]])
    write('global_bounds','weight VPR paths gain '+labels,totals)
if __name__=='__main__':run()
