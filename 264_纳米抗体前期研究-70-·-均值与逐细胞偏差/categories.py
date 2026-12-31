from analysis import *
from itertools import combinations_with_replacement as cw
def path(p):
    a,h,c=p
    u,v,w=int(a!=h),int(c!=h),int(a!=c)
    t=int(a==c!=h)
    j=int(len(set(p))==3)
    assert u+v-w==2*t+j
    return u,v,w,t,j
def table(z,k,p,q):
    r=[0]*(k*k)
    for cell in z:r[cell[p]*k+cell[q]]+=1
    return tuple(r)
def features(z,k):
    X,Y,Z=[table(z,k,i,j)for i,j in [(0,1),(1,2),(0,2)]]
    u,v,w,t,j=map(sum,zip(*map(path,z)))
    a=[sum(X[i*k:(i+1)*k])for i in range(k)]
    h=[sum(X[i::k])for i in range(k)]
    excess=u-sum(max(a[i]-h[i],0)for i in range(k))
    K=sum(Z[i*(k+1)]-Y[i*(k+1)]for i in range(k)if a[i]>h[i])
    assert max(0,K)<=t<=K+excess
    d=tuple(Z[i*(k+1)]for i in range(k))
    return X,Y,Z,d,u,v,w,t,j,K,excess
def candidates(z,k=3):
    x,y,*rest=features(z,k)
    local=[]
    lower=upper=0
    for h in range(k):
        src=sorted(a for a,b,c in z if b==h)
        dst=sorted(c for a,b,c in z if b==h)
        m=len(src)
        lower+=sum(max(0,src.count(i)+dst.count(i)-m)for i in range(k)if i!=h)
        upper+=sum(min(src.count(i),dst.count(i))for i in range(k)if i!=h)
        def enumerate_layer(i,left,current):
            if i==m:
                yield tuple(current)
                return
            for j,v in enumerate(left):
                if j and v==left[j-1]or i and src[i]==src[i-1]and v<current[-1][2]:continue
                yield from enumerate_layer(i+1,left[:j]+left[j+1:],current+[(src[i],h,v)])
        local.append(list(enumerate_layer(0,dst,[])))
    allrows=[features(sum(parts,()),k)for parts in product(*local)]
    assert all(r[:2]==(x,y)for r in allrows)
    assert (min(r[7]for r in allrows),max(r[7]for r in allrows))==(lower,upper)
    return allrows
def small(k,n):
    # Group by three observed pair tables
    cells=list(product(range(k),repeat=3))
    g={}
    total=0
    for q in cw(cells,n):
        x,y,z,d,u,v,w,t,j,K,e=features(q,k)
        total+=1
        key=(x,y,z)
        l,h,_=g.get(key,(t,t,u))
        g[key]=min(l,t),max(h,t),u
    assert all(2*(h-l)<=u for l,h,u in g.values())
    return [k,n,total,len(g),sum(l!=h for l,h,_ in g.values()),max(F(h-l,u)if u else F(0)for l,h,u in g.values())]
if __name__=='__main__':
    res=[]
    for group,scale in product('LS',('tertiles','pct2','pct5','pct10')):
        z=[tuple(int(r[k])for k in 'AHC')for r in read('classes')if r['group']==group and r['scale']==scale]
        given=features(z,3);q=candidates(z)
        u,v,w,t,j,K,e=given[4:]
        for key,add in [('adjacent',[]),('plus_W',[6]),('plus_diag',[3]),('all_pairs',[2]),('plus_J_and_W',[6,8])]:
            zz=[r[7]for r in q if all(r[i]==given[i] for i in add)]
            assert t in zz
            res.append([group,scale,key,u,v,w,t,j,K,e,len(zz),min(zz),max(zz),','.join(map(str,sorted(set(zz))))])
    write('information','group scale summary U V W T J K excess compatible_tables minT maxT values',res)
    proof=[]
    for b in (0,1):
        z=[(a,h,(b-a-h)%3)for a,h in product(range(3),repeat=2)]
        x,y,r,d,u,v,w,t,j,K,e=features(z,3)
        assert x==y==r==(1,)*9 and t==b*3 and u==6
        proof.extend([b,*p,*path(p)]for p in z)
    write('equal_tables','example A H C U V W T J',proof)
    chk=[small(k,n)for k,maxn in [(2,8),(3,5)]for n in range(1,maxn+1)]
    write('enumeration','labels n integer_tables pair_sets ambiguous max_width',chk)
    print('Integer cases',sum(r[2]for r in chk))
