"""Post hoc stress tests. Vary percentages in percentage points."""
from analysis import *
def interval(V,h):
    low=max(max(0,b-h)for t,r,p,b,d in V)
    high=min(min(100,(b+h)*(p-h)/(2*(p-h)-100))if p-h>50 else 100 for t,r,p,b,d in V)
    return low,high
def main():
    eps=[];pair=[];missing=[];evidence=[]
    for i,V in cells().items():
        T,R,P,B,D=zip(*V)
        # Minimize max |p_j - x T_j| where x=100/N.
        gap=max([0]+[(P[j]*T[k]-P[k]*T[j])/(T[j]+T[k])for j,k in permutations(range(3),2)]+[P[j]-100*T[j]/max(T+R) for j in range(3)])
        x=max((p-gap)/t for p,t in zip(P,T))
        assert x>0 and 100/x>=max(T+R)-1e-8
        assert abs(max(abs(p-t*x)for p,t in zip(P,T))-gap)<1e-8
        eps.append([i,gap,100/x,*[t*x for t in T]])
        if B[0]==None:continue
        a=0;b=100
        for _ in range(60):
            m=(a+b)/2
            l,h=interval(V,m)
            if l<=h:b=m
            else:a=m
        pair.append([i,*interval(V,0),*interval(V,.5),b])
        def lower(A):return max(0,max(max(0,y-.5)for y in A)-min(min(100,y+.5)for y in A))
        def upper(A):return max(min(100,A[j]+.5)-max(0,A[k]-.5)for j,k in permutations(range(3),2))
        evidence.append([i,lower(B),upper(B),lower(D),upper(D),lower(D)-upper(B),upper(D)-lower(B)])
    write('tolerance','cell min_pp N pG pE pI',eps)
    write('pair_tolerance','cell low high low_round high_round min_pp',pair)
    write('span_rounding','cell raw_min raw_max adj_min adj_max change_min change_max',evidence)
    z=read('missing')
    for mode in ['any','inside_other_pair','inside_observed_G']:
        totals={}
        for key,j in [('raw',3),('adjusted',4)]:
            rows=[v for i,v in cells().items()if i[0]=='S'and v[0][3]!=None]
            total=sum(span([t[j] for t in v])for v in rows)
            L=H=total
            for i in ('S1','S2'):
                others=[t[j]for t in cells()[i][1:]]
                if mode=='any':lo,hi=0,100
                if mode=='inside_other_pair':lo,hi=min(others),max(others)
                if mode=='inside_observed_G':lo,hi=min(v[0][j]for v in rows),max(v[0][j]for v in rows)
                vals=[span(others+[v])for v in range(lo,hi+1)]
                L+=min(vals);H+=max(vals)
            totals[key]=L,H
        a,b=totals['raw'];c,d=totals['adjusted']
        missing.append([mode,a,b,c,d,(c-b)/9,(d-a)/9])
    write('completion','rule raw_lo_sum raw_hi_sum adj_lo_sum adj_hi_sum min_change max_change',missing)
if __name__=='__main__':main()
