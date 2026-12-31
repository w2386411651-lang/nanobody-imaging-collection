"""Cheng Fig. 7b. Coordinates increase downwards. Raw OD only."""
from check_observed import worst5
from summarize import inp,put,Q,from_variances
from itertools import product,combinations

def vertices(row,e):
    t,b=Q(row['err_top']),Q(row['err_bottom'])
    low,high=Q(row['low'])-e,Q(row['high'])+e
    # Intersect outline and 2 cap strips. a*center+b*sd=c
    lines=[(1,-1,t-e),(1,-1,t+e),(1,1,b-e),(1,1,b+e),(1,0,low),(1,0,high),(0,1,Q(0))]
    v=set()
    for (a,h,c),(f,g,k) in combinations(lines,2):
        det=a*g-f*h
        if det==0:continue
        x,s=(g*c-h*k)/det,(a*k-f*c)/det
        if low<=x<=high and s>=0 and abs(x-s-t)<=e and abs(x+s-b)<=e:v.add((x,s))
    assert v
    return sorted(v)
def box(v,k):
    return min(t[k]for t in v),max(t[k]for t in v)
def lower(d,r,s):
    assert d>0
    h,k=r[1],s[1]
    M,m=max(h,k),min(h,k)
    # Box relaxation. T1,2,4 increase in both SDs. Also bound T3,T6.
    t=[2*(h+k),2*M+m,max(2*h-s[0],2*k-r[0],h+k),h+k,max(h-s[0],k-r[0],Q(0))]
    return 3+sum(3*d*d>x*x for x in t)+int(worst5(d,r,s))
def main():
    rows=[]
    for e in (2,5):
        for i in range(1,7):
            a,b=[vertices(z,e) for z in inp('source/opt') if int(z['pos'])==i]
            d=box(a,0)[0]-box(b,0)[1]
            r,s=box(a,1),box(b,1)
            lo=lower(d,r,s)
            L,x,u,y,v=min((from_variances(x-y,u*u,0,v*v)[0],x,u,y,v) for (x,u),(y,v)in product(a,b))
            assert lo<=L
            # For all nine strict wins the criterion is linear in both centers and SDs.
            # A strict linear inequality on every vertex holds on the whole polytope.
            sharp=9 if L==9 else lo
            assert L==sharp
            rows.append([e,i,str(d),*r,*s,lo,L,sharp,x,u,y,v])
            print(e,i,lo,L)
    put('optical','px pos min_gap sdA_lo sdA_hi sdB_lo sdB_hi outer_lower feasible_low sharp_low centerA sdA centerB sdB',rows)
if __name__=='__main__':main()
