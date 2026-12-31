"""Exact finite distributions conditional on retained counts."""
from analysis import *
from math import exp,isclose
from functools import lru_cache
from pairs import exact
def getpairs():
    return [(int(r['GA']),int(r['G5M']),*[tuple(int(r[a+'_'+b+str(t)])for b in rings for t in range(1,9))for a in algs])for r in read('segments')]
@lru_cache(None)
def law(hist,k):
    M={(0,0):1}
    for x in hist:
        L=Counter()
        for (q,t),v in M.items():
            for m in range(min(x,k-q)+1):
                L[q+m,t+(m==2)]+=v*comb(x,m)
        M=L
    h=Counter({j:v for (x,j),v in M.items()if x==k})
    assert sum(h.values())==comb(sum(hist),k)
    return tuple(sorted(h.items()))
def dist(t,k):
    return law(tuple(sorted(u for u in t if u)),k)
def tilt(P,z):
    return fsum(u*n*exp(z*u)for u,n in P)/fsum(n*exp(z*u)for u,n in P)
def main():
    T=getpairs(); N=len(T);W=100/(16*N)
    U=[[],[]];sub=[];proof=[];joint=Counter();nu=[];p0=0
    for i,j,x,y in T:
        k=min(sum(x),sum(y));A,B=dist(x,k),dist(y,k)
        joint.clear()
        for (a,n),(b,m)in product(A,B):joint[b-a]+=m*n
        total=sum(joint.values())
        mu=fsum(d*w for d,w in joint.items())/total
        var=fsum((d-mu)**2*w for d,w in joint.items())/total
        assert isclose(mu,exact(y,k)-exact(x,k),abs_tol=1e-10)
        sub.append([i,j,k,min(joint),max(joint),mu,var,sum(v for d,v in joint.items()if d>0)/total])
        for l,P in enumerate([A,B]):
            U[l].append(P)
            proof.extend((i,j,algs[l],v,f)for v,f in P)
    # Incremental weighting of subsets. No Monte Carlo uncertainty.
    Z=[Counter(t) for t in U]
    def total(l,b):return sum(freq*tilt(P,b)for P,freq in Z[l].items())
    def diff(z):return W*(total(1,-z)-total(0,z))
    assert diff(0)>0>diff(20)
    l,h=0,20
    for _ in range(65):
        t=(l+h)/2
        if diff(t)>0:l=t
        else:h=t
    nvalues=[-1,-.5,-.25,0,.1,.2,.25,.5,1,2,3,4,h]
    for z in sorted(nvalues):
        nu.append([z,exp(z),W*total(0,z),W*total(1,-z),diff(z),W*(total(1,z)-total(0,z)),int(z==h)])
    write('tilt','lambda factor GA_pct G5M_pct adverse_pp same_bias_pp zero',nu)
    write('subsets','GA G5M kept min_diff max_diff mean_diff var_diff pr_B_gt_A',sub)
    write('subset_law','GA G5M method two subsets',proof)
    write('deletion','pores min_pp max_pp random_pp random_sd_pp forced_B forced_A zero_possible critical_factor',[[N,*[W*sum(t[k]for t in sub)for k in (3,4,5)],W*sqrt(sum(t[6]for t in sub)),sum(t[3]>0 for t in sub),sum(t[4]<0 for t in sub),sum(t[3]<=0<=t[4]for t in sub),exp(h)]])
if __name__=='__main__':main()
