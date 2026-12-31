"""Distinct global sector assignments on the 10^-6 degree grid."""
from analysis import *
def scan(V,n,goal):
    R=count(n,V,0)
    events=defaultdict(list)
    for i,u in V:events[(u+D//2)%D+1].append((i,sector(u,0)))
    H=list(freq(R,True));best=10**9;winning=[];L=0
    for x in sorted(list(events.keys()|{D})):
        distance=sum(abs(b-c)for b,c in zip(H,goal))
        best=min(best,distance)
        if distance==0:
            if winning and winning[-1][1]==L:winning[-1]=(winning[-1][0],x)
            else:winning.append((L,x))
        L=x
        for i,j in events[x]:
            for k,d in ((j,-1),(j-1,1)):
                v=R[i][k];H[min(3,v)]-=1;H[min(3,v+d)]+=1;R[i][k]+=d
    assert tuple(H)==freq(count(n,V,0),True)
    return best,winning
def main():
    B,ids,dup,data=source()
    hist=[];matches=[];fit=[];minima=[]
    for h in read('source/published'):
        a,b=h['method'],h['ring'];n=int(h['pores'])
        v=tuple(int(h[k])for k in ('n0','n1','n2','n3plus'))
        N=sum(v);m=n*8-N;w,x,y,z=v
        r=[1-sqrt(w/N),sqrt(y/N),(x+2*y)/(2*(w+x+y)),(x+2*y+2*z)/(2*N)]
        fit.append([a,b,n,N,m,y/(8*n)*100,(y+m)/(8*n)*100,100*y/N,100*z/N,100*(y+z)/(8*n),*map(lambda t:100*t,r),h['mle_pct'],(x+2*y+3*z)])
        for j in range(1,13):
            V=data[a,j,b];p=phase([u for _,u in V])
            T=count(n,V,p);f=freq(T,True);missing=8*n-sum(f)
            best,I=scan(V,n,v)
            for l,u in I:matches.append([a,b,j,l/1e6,u/1e6,p/1e6,int(l<=p<u)])
            hist.append([a,b,j,len(V),missing//8,p/1e6,*f,best,len(I)])
        N=8*n
        pmax=1-sqrt(w/N);pmin=sqrt(y/N)
        candidates=[pmin,pmax]
        if x/N<=.5:
            a1=(1-sqrt(1-2*x/N))/2;candidates.extend([a1,1-a1])
        grid=candidates+[0.,.5,1.]
        val,P=max((sum(min(u/N,mass) for u,mass in zip(v,[(1-p)**2,2*p*(1-p),p*p])),p)for p in grid)
        minima.append([a,b,100*pmin,100*pmax,100*P,100*(1-val),100*(sum(v[:3])/N-val),N-sum(v[:3])])
    write('table','method ring pores listed missing low_pct high_pct observed_pct over_pct both_or_more_pct p0 p2 p_drop p_cap mle min_points',fit)
    write('sweep','method ring iteration points zero_rings center n0 n1 n2 n3plus min_L1 match_intervals',hist)
    write('phase_matches','method ring iteration from_deg to_exclusive_deg natural_deg inside',matches)
    write('binomial','method ring p2_lower p0_upper best_p nonoverlap_pct extra_pct unknown',minima)
if __name__=='__main__':main()
