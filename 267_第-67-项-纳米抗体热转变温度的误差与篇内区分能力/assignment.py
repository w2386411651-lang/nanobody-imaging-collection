"""Exact integer matching costs, with complementary slackness checks."""
from partition import cents
from analysis import *
from math import lcm,gcd,factorial,prod
from fractions import Fraction as F
from bisect import bisect_left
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
def matrix(g):
    a,b,y=[cents(g,k)for k in ('old','new','target')]
    return [[abs(x-t)-abs(z-t)for t in y] for x,z in zip(a,b)],y
def bounds(d,y,rule):
    ss=[]
    for s in (1,-1):
        c=[[s*x if rule=='free' or (rule=='identity'and i!=j)or (rule=='value'and y[i]!=y[j])else INF for j,x in enumerate(r)]for i,r in enumerate(d)]
        opt=hungarian(c)
        if opt is None:return None
        ss.append(s*opt[0])
    return ss
def moments(d):
    n=len(d);rs=list(map(sum,d));cs=list(map(sum,zip(*d)));u=sum(rs)
    a=sum((x*n*n-n*(rs[i]+cs[j])+u)**2 for i,r in enumerate(d)for j,x in enumerate(r))
    return F(u,n),F(a,n**4*(n-1))
def pack(hist,b):
    data=bytearray((max(hist)+1)*b)
    for i,x in hist.items():data[i*b:(i+1)*b]=x.to_bytes(b,'little')
    return int.from_bytes(data,'little')
def unpack(v,b):
    raw=v.to_bytes(((v.bit_length()+8*b-1)//(8*b))*b,'little')
    return {i//b:x for i in range(0,len(raw),b)if (x:=int.from_bytes(raw[i:i+b],'little'))}
def distribution(d):
    n=len(d);m=factorial(n);b=(m.bit_length()+7)//8
    base=sum(map(min,d))
    a=sorted([[v-min(r)for v in r]for r in d],key=max)
    step=gcd(*sum(a,[]))or 1
    dp={0:1};end=(1<<n)-1
    for r in a:
        moves={1<<j:8*b*(x//step)for j,x in enumerate(r)}
        nxt=defaultdict(int)
        for mask,poly in dp.items():
            empty=end^mask
            while empty:
                bit=empty&-empty;empty^=bit
                nxt[mask|bit]+=poly<<moves[bit]
        dp=nxt
    h={base+step*k:v for k,v in unpack(dp[end],b).items()}
    assert sum(h.values())==m
    u,v=moments(d)
    assert sum(k*count for k,count in h.items())==u*m
    assert sum(k*k*count for k,count in h.items())==(v+u*u)*m
    return h
def combine(terms):
    scale=lcm(*[w for h,w in terms])
    total=prod(sum(h.values()) for h,w in terms)
    b=(total.bit_length()+7)//8
    start=0;polys=[]
    for h,w in terms:
        bottom=min(h);start+=bottom*(scale//w)
        polys.append({(k-bottom)*(scale//w):x for k,x in h.items()})
    step=gcd(*[k for a in polys for k in a])or 1
    z=prod(sorted([pack({k//step:v for k,v in a.items()},b)for a in polys],key=int.bit_length))
    h={start+step*i:x for i,x in unpack(z,b).items()}
    assert sum(h.values())==total
    return scale,h
def tail(terms,obs):
    a,p=combine([z for j,z in enumerate(terms)if len(G[list(G)[j]])in (11,5,2)])
    b,q=combine([z for j,z in enumerate(terms)if len(G[list(G)[j]]) not in (11,5,2)])
    scale=lcm(a,b);cut=obs*scale;assert cut.denominator==1
    keys=sorted(q,reverse=True);i=0;ge=count=0
    for k in sorted(p):
        while i<len(keys) and k*(scale//a)+keys[i]*(scale//b)>=cut:
            count+=q[keys[i]];i+=1
        ge+=p[k]*count
    return ge,sum(p.values())*sum(q.values())
def run():
    dist={};details=[];profiles=[];results=[]
    for label,g in G.items():
        d,y=matrix(g);h=distribution(d);dist[label]=h
        u,v=moments(d);diag=sum(d[i][i]for i in range(len(g)))
        assert bounds(d,y,'free')==[min(h),max(h)]
        for rule in ['free','identity','value']:
            lo,hi=bounds(d,y,rule);details.append([label,rule,len(g),diag,lo,hi,float(u),sqrt(v)])
        profiles.extend([[label,k,count]for k,count in sorted(h.items())])
    for wt in ['papers','rows']:
        terms=[(dist[k],len(g) if wt=='papers' else 1)for k,g in G.items()]
        unit=(len(G)if wt=='papers'else sum(map(len,G.values())))*100
        for rule in ['free','identity','value']:
            rows=[r for r in details if r[1]==rule]
            obs,lo,hi=[sum(F(r[i],w)for r,(_,w) in zip(rows,terms))for i in [3,4,5]]
            more=['']*5
            if rule=='free':
                u=sum(r[6]/w for r,(_,w)in zip(rows,terms))
                sd=sqrt(sum((r[7]/w)**2 for r,(_,w)in zip(rows,terms)))
                ge,total=tail(terms,obs)
                assert total==prod(factorial(len(g))for g in G.values())
                more=[u/unit,sd/unit,ge,total,ge/total]
            results.append([wt,rule,*[float(z/unit) for z in (obs,lo,hi)],*more])
    write('histogram','group gain_sum_centiC count',profiles)
    write('matching','group rule n observed_sum_centiC minimum maximum mean_free sd_free',details)
    write('reference','weight rule observed minimum maximum mean sd ge permutations prop_ge',results)
if __name__=='__main__':run()
