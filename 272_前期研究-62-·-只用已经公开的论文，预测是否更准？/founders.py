"""Backward recursion by starting set, independent of forward DP extrema."""
from paths import *
def run():
    n=len(MAIN);k=5;J=1<<n
    graph,_=edges(MAIN,k)
    out=[]
    for field in (0,1):
        d={J-1:(0,0,0,1)}
        for s in range(J-2,-1,-1):
            t=s.bit_count()
            if t<k:continue
            low=high=None;count=tot=0
            for i,r in graph[s].items():
                cost=r[field]
                l,h,b,m=d[s|1<<i]
                if low is None or l+cost<low:low=l+cost
                if high is None or h+cost>high:high=h+cost
                count+=m;tot+=b+m*cost
            d[s]=low,high,tot,count
        rows=[(s,v)for s,v in d.items() if s.bit_count()==k]
        assert len(rows)==comb(n,k) and all(v[3]==factorial(n-k)for s,v in rows)
        t=R*(n-k)
        for diff in [-1,0,1,2,3,4,5]:
            y=[v for s,v in rows if diff<0 or k-(s&31).bit_count()==diff]
            assert diff<0 or len(y)==comb(5,diff)*comb(10,diff)
            assert all(abs(v[0])*2>n-k and abs(v[1])*2>n-k for v in y)
            l=sum(v[0]>0 for v in y);b=sum(v[1]<0 for v in y)
            out.append(dict(rule=['line','gate'][field],replaced=diff,sets=len(y),always_worse=l,
                    always_better=b,mixed=len(y)-l-b,low=min(v[0]for v in y)/t,high=max(v[1]for v in y)/t,
                    avg=F(sum(v[2]for v in y),t*sum(v[3]for v in y))))
        for i,key in [(-1,'all'),(0,'fixed')]:
            a=next(a for a in read('orders')if a['pool']==key and a['rule']==['line','gate'][field])
            b=out[-6+i]
            for h in ('low','high','avg'):assert fmt(b[h])==a[h]
    save('founders',out)
if __name__=='__main__':run()
