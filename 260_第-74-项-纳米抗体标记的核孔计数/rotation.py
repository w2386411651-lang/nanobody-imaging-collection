"""Exact event scan for the paired subset. Center can shift by any integer microdegree."""
from subsets import getpairs
from pairs import mass
from analysis import *
from bisect import bisect_right
H=D//2
def one(U,K,V,sgn):
    phi=phase([u for _,u in V]);events=defaultdict(list);t={k:[0]*8 for k in U}
    for i,y in V:
        if i not in U:continue
        a=(y-phi+H)%D
        # first offset strictly after boundary in [-H,H)
        e=(a+H)%D-H+1
        b=sector(y,phi-H)
        t[i][b]+=1;events[e].append((i,b))
    def term(i,c):return (int(c==2),mass(U[i],K[i],c),int(c>2))
    cur=[sgn*sum(term(i,c)[j]for i,w in t.items()for c in w)for j in range(3)]
    score={i:sum(max(0,c-2)for c in w)for i,w in t.items()}
    best=score.copy()
    R={-H:tuple(cur)}
    for e,keys in sorted(events.items()):
        if e==H:continue
        for i,b in keys:
            for k,q in ((b,-1),(b-1,1)):
                x=t[i][k];y=x+q
                old=term(i,x);new=term(i,y)
                for j in range(3):cur[j]+=sgn*(new[j]-old[j])
                score[i]+=max(0,y-2)-max(0,x-2)
                t[i][k]=y
        for i,b in keys:best[i]=min(best[i],score[i])
        R[e]=tuple(cur)
    return R,best
def main():
    pairs=getpairs();B,ids,dup,data=source()
    N=len(pairs);W=100/(16*N)
    T=[];invs=[];summary=[];curves=[]
    for j,a in enumerate(algs):
        U={v[j]:sum(v[2+j])for v in pairs}
        K={v[j]:min(sum(v[2]),sum(v[3]))for v in pairs}
        M=[]
        for b in rings:
            r,best=one(U,K,data[a,12,b],2*j-1)
            T.append(r);M.append(best)
        for i in U:invs.append([a,i,M[0][i],M[1][i],M[0][i]+M[1][i]])
    keys=[sorted(r)for r in T]
    def at(p,u):
        return [sum(i[j] for i in (r[s[bisect_right(s,v)-1]]for s,r,v in zip(keys,T,u)))*W for j in range(3)]
    for k in range(-90,90):
        u=k*250000
        curves.append([u/1e6,*at(None,[u]*4)])
    write('rotation','offset_deg raw_pp same_pore_pp over_pp',curves)
    write('unavoidable','method pore CR NR total',invs)
    cuts=sorted(set().union(*keys))
    values=[(x,y-1,at(None,[x]*4))for x,y in zip(cuts,cuts[1:]+[H])]
    for j,label in enumerate(['raw','same_pore','over']):
        def bounds(u):
            lo=[];hi=[];cl=[];ch=[]
            for k,r in zip(keys,T):
                lo0=k[bisect_right(k,-u)-1];l0=bisect_right(k,-u)-1;h0=bisect_right(k,u)
                tr=[(r[p][j],max(p,-u)) for p in k[l0:h0]]
                l,x=min(tr);v,y=max(tr)
                lo.append(l);hi.append(v);cl.append(x);ch.append(y)
            return sum(lo)*W,sum(hi)*W,cl,ch
        for u in (0,1000000,2500000,5000000,10000000,11250000,15000000,H):
            a,b,x,y=bounds(u)
            L=[p[j]for l,h,p in values if l<=u and h>=-u]
            assert abs(a-at(None,x)[j])<1e-7 and abs(b-at(None,y)[j])<1e-7
            summary.append([label,u/1e6,min(L),max(L),a,b,*[v/1e6 for v in x+y]])
        lo,hi=0,H
        rev=bounds(hi)[0]<=0
        if rev:
            while lo+1<hi:
                m=(lo+hi)//2
                if bounds(m)[0]<=0:hi=m
                else:lo=m
        a,b,x,y=bounds(hi)
        L=[p[j]for l,h,p in values if l<=hi and h>=-hi]
        summary.append([label+'_first_nonpositive' if rev else label+'_no_reversal',hi/1e6,min(L),max(L),a,b,*[v/1e6 for v in x+y]])
    write('rotation_bounds','outcome range_deg shared_min shared_max independent_min independent_max lo_A_C lo_A_N lo_B_C lo_B_N hi_A_C hi_A_N hi_B_C hi_B_N',summary)
if __name__=='__main__':main()
