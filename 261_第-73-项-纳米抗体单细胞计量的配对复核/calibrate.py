"""Within-cell consistency, calibration and sensitivity."""
from analysis import *
from math import log,exp,isclose
def ratio(x):return max(x)/min(x)
def calibration(bounds):
    # gains in log units. log a_j >= log a_k + log(L_ij/U_ik) - log r.
    J=range(3)
    edges={(j,k):max((log(l[j]/u[k]),i) for i,(l,u)in bounds.items())for j,k in permutations(J,2)}
    def cyc(c):return list(zip(c,c[1:]+c[:1]))
    val,c=max((sum(edges[e][0]for e in cyc(c))/len(c),c)for m in (2,3)for c in permutations(J,m))
    v=max(0,val);g=[0.]*3
    for _ in J:g=[max([g[j]]+[g[k]+edges[j,k][0]-v for k in J if j!=k])for j in J]
    gains=[exp(x-g[0])for x in g]
    for l,u in bounds.values():
        assert max(a/b for a,b in zip(l,gains))<=min(a/b for a,b in zip(u,gains))*exp(v)+1e-6
    return [exp(v),''.join('GEI'[x]for x in c),'/'.join(edges[e][1]for e in cyc(c)),*gains]
def main():
    C=cells();counts=[];sensitivity=[];dimer=[];bounds={};overall=[];drop=[];summaries=[];orig=[];models=[];channels=[]
    for s in 'SU':
        G={i:v for i,v in C.items()if i[0]==s}
        A={i:v for i,v in G.items()if all(z[3]!=None for z in v)}
        pavg=[avg(m[2]for m in g) for g in zip(*G.values())]
        for key,M in [('available',G),('complete',A)]:
            for j,g in enumerate(zip(*M.values())):
                y=[x for x in g if x[3]!=None]
                orig.append([s,key,'GEI'[j],len(g),len(y),avg(v[2]for v in g),avg(v[3]for v in y),avg(v[4]for v in y)])
        for i,V in G.items():
            T,R,P,B,D=zip(*V); assert len(set(R))==1
            R=R[0]
            X=[100*t/p for t,p in zip(T,P)]
            L=[100*t/(p+.5) for t,p in zip(T,P)]
            H=[100*t/(p-.5) for t,p in zip(T,P)]
            bounds[i]=L,H
            group=[100*t/p for t,p in zip(T,pavg)]
            low=max(1,max(L)/min(H))
            high=max(H[j]/L[k]for j,k in permutations(range(3),2))
            counts.append([s,i,R,*T,*X,ratio(T),ratio(X),low,high,ratio(group),min(X)/R])
            z=[x-R for x in X]
            assert min(z)>0
            need=max(t-R*p/100 for t,p in zip(T,P))
            w=max(need,sqrt(min(z)*max(z)))
            K=max(w/min(z),max(z)/w)
            hidden=[(t-R*p/100)/w for t,p in zip(T,P)]
            assert all(0<a<=1+1e-10 for a in hidden)
            assert all(isclose(p/100/a,b)for p,a,b in zip(P,hidden,[w/x for x in z]))
            sensitivity.append([s,i,R+need,R+w,K,*hidden])
            for j,(t,r,p,b,d) in enumerate(V):
                if b==None:continue
                upper=min(100,b*p/(2*p-100))if p>50 else 100
                lo=b*p/100;hi=min(100,200-2*p+lo)
                models.append([i,'GEI'[j],b,d,p,100*b/p,100*b/pavg[j],b,upper,lo,hi])
            if i in A:
                naive=[100*b/p for b,p in zip(B,P)]
                gp=[100*b/p for b,p in zip(B,pavg)]
                delta=span(D)-span(B)
                dimer.append([s,i,*B,*D,span(B),span(D),delta,span(naive),span(gp),max(B),min(y[8] for y in models[-3:]),max(y[9] for y in models[-3:]),min(y[10] for y in models[-3:])])
        for key,index,field,rows in [('count',9,10,counts),('dimer',8,9,dimer)]:
            data=[v for v in rows if v[0]==s]
            for omit in ['none']+[v[1]for v in data]:
                r=[v for v in data if v[1]!=omit]
                b=[v[index] for v in r];d=[v[field]for v in r]
                diff=[y-x for x,y in zip(b,d)]
                drop.append([s,key,omit,len(r),avg(b),avg(d),avg(diff),median(b),median(d),min(d),max(d),sum(x<0 for x in diff),diff.count(0),sum(x>0 for x in diff)])
        for j,k in combinations(range(3),2):
            for mm,data in [('complete',A),('available',G)]:
                z=[V for i,V in data.items()if V[j][3]!=None and V[k][3]!=None]
                for col,f in [(3,'raw'),(4,'adjusted')]:
                    diff=[v[j][col]-v[k][col] for v in z]
                    channels.append([s,mm,'GEI'[j]+'GEI'[k],f,len(z),avg(diff),avg(map(abs,diff)),min(diff),max(diff)])
    for state in ('S','U','all'):
        data={i:t for i,t in bounds.items() if state=='all'or i[0]==state}
        for omit in ['none']+list(data):
            r={i:v for i,v in data.items() if i!=omit}
            overall.append([state,omit,len(r),*calibration(r)])
    write('totals','state cell R T_G T_E T_I X_G X_E X_I before after best_round worst_round pooled_p min_X_over_R',counts)
    write('conditional','state cell min_N optimum_N factor qG qE qI',sensitivity)
    write('scaling','state omit n minimum_ratio cycle cells gainG gainE gainI',overall)
    write('spans','state cell G0 E0 I0 G1 E1 I1 before after change naive pooled equal_low equal_high free_low free_high',dimer)
    write('means','state set method n n_pair p raw adjusted',orig)
    write('channels','state set pair field n bias mean_abs low high',channels)
    write('bounds','cell method raw adjusted p simple pooled equal_low equal_high free_low free_high',models)
    write('leaveout','state outcome omit n raw_mean adj_mean mean_change raw_median adj_median adj_min adj_max smaller equal larger',drop)
    gap=[]
    for i in ['S1','S2']:
        for j in [3,4]:
            a,b=[t[j]for t in C[i][1:]]
            gap.append([i,'raw'if j==3 else 'adjusted',a,b,abs(a-b),max(max(a,b),100-min(a,b))])
    write('missing','cell field E I min_span max_span',gap)
if __name__=='__main__':main()
