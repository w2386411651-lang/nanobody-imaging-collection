"""Threshold integral and per-group direction comparisons."""
from assignment import *
def sign(x):return int(x>0)-int(x<0)
def integral(y,order,values):
    v=sorted(values);points=sorted(set(y+v));area=F(0)
    for t,end in zip(points,points[1:]):
        offset=0
        for score in sorted(set(order)):
            g=[a for a,b in zip(y,order) if b==score]
            a=sum(x>t for x in g);n=len(g)
            b=sum(x>t for x in v[offset:offset+n])
            offset+=n
            area+=F((end-t)*(a*(n-b)+b*(n-a)),n)
    assert abs(float(area)/len(y)-hybrid(y,order,values)[1])<1e-9
    return area/(100*len(y))
def inspect():
    results=[]
    for label,r in G.items():
        y,x,z=[cents(r,k)for k in ['target','old','new']]
        q=compare(y,x,z)
        o1=integral(y,x,x)-integral(y,z,x);o2=integral(y,x,z)-integral(y,z,z)
        assert abs(float((o1+o2)/2)-q['order']/100)<1e-9
        pairs=[(sign(a-d),sign(b-e),sign(c-f))for (a,b,c),(d,e,f) in combinations(zip(y,x,z),2) if a!=d]
        row=dict(group=label,method=r[0]['method'],n=len(r),pairs=len(pairs),changed=sum(b!=c for a,b,c in pairs),early=float(o1),final=float(o2),order=float((o1+o2)/2))
        for j,pred in enumerate([x,z],1):
            s=single(y,pred);width=(s['worst']-s['best'])/100
            length=max(0,min(max(pred),max(y))-max(min(pred),min(y)))/100
            assert (length==0)==(abs(width)<1e-9)
            row.update({k+str(j):v for k,v in dict(width=width,overlap=length,direction=s['order'],error=s['mae']/100,pair_mae=s['diff']/100).items()})
        results.append(row)
    out('directions',results)
if __name__=='__main__':inspect()
