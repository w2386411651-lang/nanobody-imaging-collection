from analysis import *
K=range(5)
hs=rows('heights')
def top(s,t='t140',dx=0):return tuple(r[t] for r in hs if r['stage']==s and r['offset']==dx)
def vals(s):return [1067-k for k in top(s)]
def norm(x):return tuple(F(k,sum(x))for k in x)
def tv(a,b):return sum(abs(x-y)for x,y in zip(a,b))/2
def line(a,h,c):
    vec=[(k-i,i-j) for i,j,k in zip(a,h,c)]
    lines=vec+[(-m,-n)for m,n in vec]
    cand={F(0),F(1)}
    for (m,n),(p,q)in combinations(lines,2):
        if n!=q:
            z=F(p-m,n-q)
            if 0<=z<=1:cand.add(z)
    return min((max(m+n*z for m,n in lines),z)for z in cand)
a,h,c=map(norm,map(vals,'AHC'))
U,V,W=tv(a,h),tv(h,c),tv(a,c)
assert all(abs(p-q)<=min(p,r) for p,q,r in zip(a,h,c))
assert all(min(p,q)<=r<=max(p,q) for p,q,r in zip(a,h,c))
assert U==V+W and W>0 and V>0
def project(z,s,t):
    g=defaultdict(F)
    for k,v in z.items():
        if v:g[k[s],k[t]]+=v
    return g
def pairmove(z,s,t):return sum(v for k,v in z.items()if k[s]!=k[t])
def recovered(z):return sum(v for (i,j,k),v in z.items()if i==k and k!=j)
def check(z):
    assert sum(z.values())==1 and min(z.values())>=0
    for l,m in enumerate((a,h,c)):
        for i in K:assert sum(v for k,v in z.items()if k[l]==i)==m[i]
    assert pairmove(z,0,1)==U
def states():
    full=defaultdict(F);least=defaultdict(F)
    for j in K:full[j,j,j]=least[j,j,j]=min(a[j],h[j])
    for i in K:
        if a[i]<=h[i]:continue
        for j in K:
            if h[j]<=a[j]:continue
            y=(c[i]-h[i])*(h[j]-c[j])/V
            e=(a[i]-c[i])*(c[j]-a[j])/W
            least[i,j,i]+=y
            least[i,j,j]+=e
            full[i,j,i]+=y+e
            full[i,i,i]-=e
            full[i,i,j]+=e
    result=[]
    for hi in (least,full):
        lo=defaultdict(F,hi)
        for (i,j,k),v in hi.items():
            if i==k and i!=j:
                lo[i,j,i]-=v
                lo[j,j,j]-=v
                lo[i,j,j]+=v
                lo[j,j,i]+=v
        check(lo);check(hi)
        assert recovered(lo)==0
        assert project(hi,0,1)==project(lo,0,1)==project(least,0,1)
        assert project(hi,1,2)==project(lo,1,2)
        result.append((lo,hi))
    return result
def mix(z,t,r):return {k:(1-r)*z.get(k,0)+r*t.get(k,0)for k in set(z)|set(t)}
def audit():
    results=states()
    long=[];pairs=[];stats=[];curve=[]
    for md,(lo,hi)in zip(('least','full'),results):
        for side,z in zip(('none','max'),(lo,hi)):
            long.extend([md,side,i+1,j+1,k+1,v,float(100*v)]for (i,j,k),v in sorted(z.items()) if v)
            stats.append([md,side,*[float(100*x)for x in (U,pairmove(z,1,2),pairmove(z,0,2),recovered(z),recovered(z)/U)]])
        for n in range(2):
            for (i,j),v in sorted(project(hi,n,n+1).items()):
                pairs.append([md,['AH','HC'][n],i+1,j+1,v,float(100*v)])
    write('paths','case end A H C mass percent',long)
    write('shared_pairs','case step first second mass percent',pairs)
    write('witnesses','case end change_AH change_HC change_AC returned_of_all returned_of_changed',stats)
    for j in range(101):
        t=F(j,100)
        lo,hi=[mix(x,y,t) for x,y in zip(*results)]
        n=V+2*W*t
        for z in (lo,hi):
            check(z)
            assert pairmove(z,1,2)==n
        assert all(project(lo,i,i+1)==project(hi,i,i+1)for i in range(2))
        assert recovered(lo)==0 and recovered(hi)==(U+n-W)/2==V+t*W
        curve.append([j,float(100*n),float(100*(n-V)),0,float(100*recovered(hi)/U)])
    write('frontier','step change_HC extra_HC lower_return upper_return',curve)
if __name__=='__main__':
    bars=[];tot=[]
    for s in 'AHC':
        for i,k in enumerate(vals(s)):
            bars.append([s,i+1,top(s)[i],float(100*k/963),float(100*norm(vals(s))[i])])
        for e in (0,2,4):
            bounds=limits(F(50*(5*z-sum(top(s))-5*y),z-t)for z,t,y in product((1066,1068),(F(1169,2),F(1173,2)),(-e,e)))
            tot.append([s,e,float(100*sum(vals(s))/963),*map(float,bounds)])
    write('composition','stage category y raw_percent normalized',bars)
    write('totals','stage top_error total low high',tot)
    fit=[]
    for dx,t in product((-1,0,1),('t64','t100','t140','t180','t220')):
        z=[[1067-y for y in top(s,t,dx)] for s in 'AHC']
        p,q,r=map(norm,z)
        gap,wt=line(*z);err,wn=line(p,q,r)
        fit.append([dx,t,max(abs(v-u)for x,s in zip(z,'AHC')for v,u in zip(x,vals(s))),float(wt),float(gap),float(wn),float(100*err),float(tv(p,q)*100),float(tv(q,r)*100),float(tv(p,r)*100)])
    write('mixture','dx threshold max_pixel_shift hot_weight_raw error_px hot_weight_norm error_pp U_pct V_pct W_pct',fit)
    audit()
    print('Composition checked',*[float(x)for x in (U,V,W,V/U)])
