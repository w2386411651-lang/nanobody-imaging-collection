from public import *
def partitions():
    splits=[];deletions=[]
    k=0
    for te in it.combinations(data,4):
        tr=[i for i in data if i not in te];k+=1
        left=sum(i.s<min(r.s for r in tr) for i in te)
        right=sum(i.s>max(r.s for r in tr) for i in te)
        outside=sum(i.t<min(r.t for r in tr) or i.t>max(r.t for r in tr) for i in te)
        band=envelope(tr,te,'TS')
        cnt=len({(round(l,7),round(u,7))for l,u in band})
        r=hold(tr,te)
        splits.append([k,int(list(te)==B),left,right,outside,cnt,*[r[m]for m in methods]])
    for q in data:
        tr=[i for i in A if i!=q];te=[i for i in B if i!=q]
        r=hold(tr,te)
        deletions.append([q.key[0],q.key,*[r[m] for m in methods]])
    save("partitions","index is_main below above outside_t unique_bands "+" ".join(methods),splits)
    save("deletions","from_table removed "+" ".join(methods),deletions)
    print('Partitions:',len(splits))
def loss(a,b,y):
    return abs(a-y)-abs(b-y)
def missing():
    extra=[b[4],b[6]]
    main=hold(A,B)
    res=[]
    for cap in [100,120]:
        target=B+extra
        guess={k:pred(A,target,k,cap) for k in methods}
        for j,k in it.combinations(methods,2):
            u=guess[j];v=guess[k]
            seen=sum(loss(a,c,x.y) for a,c,x in zip(u,v,B))
            room=sum(abs(a-c)for a,c in zip(u[4:],v[4:]))
            lo=seen-room;hi=seen+room
            res.append([cap,j,k,seen/4,room/6,lo/6,hi/6])
    save('missing','cap method1 method2 observed_diff radius lower_diff upper_diff',res)
def lines():
    y=[x.y for x in B];box={k:envelope(A,B,k)for k in M}
    def values(z):
        return {**{k:mae(at(w,z),y)for k,w in box.items()},**{k:mae(pred(A,B,k),y)for k in ('median','copy')}}
    knots={0.,1.}
    for k in M:
        for (l,u),r in zip(box[k],y):
            if l<r<u:knots.add((r-l)/(u-l))
    ordered=sorted(knots)
    for a1,b1 in zip(ordered,ordered[1:]):
        x,z=values(a1),values(b1)
        for k in ['T','median','copy','S']:
            d,f=x[k]-x['TS'],z[k]-z['TS']
            if d*f< -1e-12:knots.add(a1+(b1-a1)*d/(d-f))
    save('lambda','fraction K T S TS median copy',([k,*values(k).values()] for k in sorted(knots)))
    save('slider','pct K T S TS median copy',([k,*values(k/100).values()]for k in range(101)))
def identical():
    # Substitute the same low CD value into all held-out positions.
    out=[]
    for z in [0,10,20,30,40,50,60,66.6,66.7,70,80,90,100]:
        test=[x._replace(s=z)for x in B]
        v=envelope(A,test,'TS')
        out.append([z,len(set(v)),*scores(at(v),[q.y for q in B])])
    save('flat_input','common_s bands mae worst rmse bias agree disagree ties',out)
if __name__=='__main__':
    partitions()
    missing()
    lines()
    identical()
