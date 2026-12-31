from analysis import *
from functools import lru_cache
def match(B,ids,dup):
    def nearest(d,e):
        res={}
        for i,(x,y) in d.items():
            ds=[((x-u)**2+(y-v)**2,j)for j,(u,v) in e.items()]
            a,j=min(ds);b,k=min(x for x in ds if x[1]!=j)
            res[i]=j,sqrt(a),sqrt(b)
        return res
    A,B1=map(B.get,algs)
    f=nearest(A,B1);back=nearest(B1,A)
    keys=defaultdict(set)
    for (a,k),indexes in ids.items():
        for i in indexes:keys[a,i].add(k)
    cert=[];p=[];groups=defaultdict(list)
    for i,(j,d,b) in f.items():
        k,v,e=back[j]
        ok=k==i and d<b and d<e
        duplic=i in dup['GA'] or j in dup['G5M']
        cert.append([i,j,d,b,e,k,int(ok),int(duplic),int(ok and not duplic and d<=30)])
        if not ok:continue
        if d<=30:groups['allow_overlap'].append((i,j))
        if duplic:continue
        for r in [10,20,30,40,60]:
            if d<=r:groups[str(r)].append((i,j))
        if d<=30 and min(b,e)>100:groups['alt100'].append((i,j))
        if d<=30 and min(b,e)>150:groups['alt150'].append((i,j))
    write('partners','GA G5M distance_nm next_G5M next_GA reverse_GA mutual overlap main',cert)
    write('overlap','method original_row pore1 pore2',[(a,k,*I)for (a,k),I in ids.items()if len(I)>1])
    for a in algs:print(a,len(dup[a]),'overlap')
    print('matched',[(k,len(t))for k,t in groups.items()])
    return groups
@lru_cache(None)
def mass(n,k,x):
    return comb(x,2)*comb(n-x,k-2)/comb(n,k) if x>=2 and k>=2 else 0.
def exact(X,k,drop=False):
    n=sum(X)
    return sum(mass(n,k,x)for x in X if x>=2 and (not drop or x==2))
def uniform(X,r):
    return sum(comb(x,2)*r**2*(1-r)**(x-2)for x in X if x>=2)
def null(X):
    k=sum(X);return k*(k-1)/(2*(2*len(X)-1))
def rows(B,data,j,off=(0,0),custom=None):
    results=[]
    for a,delta in zip(algs,off):
        t=[]
        for b in rings:
            v=data[a,j,b]
            ph=(custom[a,b]if custom else phase([u for _,u in v]))+delta
            t.append(count(len(B[a]),v,ph))
        results.append([x+y for x,y in zip(*t)])
    return results
def metrics(x,y):
    k=min(sum(x),sum(y));r=min(sum(x[:8]),sum(y[:8]));s=min(sum(x[8:]),sum(y[8:]))
    return [[sum(t),t.count(2),16-t.count(0),sum(v>2 for v in t),sum(max(0,v-2)for v in t),exact(t,k),exact(t[:8],r)+exact(t[8:],s),exact(t,k,True),null(t),null(t[:8])+null(t[8:]),t[:8].count(2),t[8:].count(2),t.count(1),max(t)]for t in (x,y)]
names='points two occupied above excess same_pore same_ring drop_over even_slots even_ring CR_two NR_two one maximum'.split()
def main():
    B,ids,dup,data=source()
    G=match(B,ids,dup)
    detail=[];summary=[];sensitivity=[];paircounts=[];hist=[]
    def describe(tag,step,A,P):
        M=[metrics(A[0][i],A[1][j])for i,j in P]
        N=len(P)
        for k,name in enumerate(names):
            x,y=zip(*[(v[k],w[k])for v,w in M])
            d=[b-a for a,b in zip(x,y)]
            unit=100/16 if k not in [10,11]else 100/8
            summary.append([tag,step,name,N,sum(x),sum(y),avg(x),avg(y),avg(d),unit*avg(d),sum(z>1e-10 for z in d),sum(abs(z)<=1e-10 for z in d),sum(z< -1e-10 for z in d)])
        if step==12 and tag=='30':
            for (i,j),(v,w) in zip(P,M):
                detail.append([i,j,*v,*w])
                paircounts.append([i,j,*A[0][i],*A[1][j]])
            for side,a in enumerate(algs):
                for b,part in [('CR',slice(0,8)),('NR',slice(8,None)),('both',slice(None))]:
                    X=[A[side][p[side]][part]for p in P]
                    c=Counter(v for x in X for v in x)
                    hist.append([a,b,len(P),sum(c.values()),c[0],c[1],c[2],sum(t for k,t in c.items() if k>2),max(c),max(map(sum,X)),sum(sum(t)>len(t)*2 for t in X),sum(max(t)>2 for t in X)])
        target=min(sum(v[0]for v in m)for m in zip(*M))
        u=[]
        for a,X in enumerate(A):
            Z=[X[p[a]]for p in P];q=target/sum(map(sum,Z))
            u.append(sum(uniform(t,q)for t in Z))
        f=[sum(v[k]for v in m) for k in [1,5,6,7]for m in zip(*M)]
        dif=[(y-x)*100/(N*16)for x,y in zip(f[::2]+u[::2],f[1::2]+u[1::2])]
        sensitivity.append([tag,step,N,*dif,100*(1-dif[1]/dif[0])])
    for j in range(1,13):
        A=rows(B,data,j)
        for tag,P in G.items():
            if j==12 or tag=='30':describe(tag,j,A,P)
    write('comparisons','set iteration measure n sum_A sum_B mean_A mean_B change per100segments higher equal lower',summary)
    write('effects','set iteration pores raw_pp same_pore_pp same_ring_pp drop_over_pp global_pp attenuated_pct',sensitivity)
    write('individual','GA G5M '+' '.join(a+'_'+u for a in algs for u in names),detail)
    write('segments','GA G5M '+' '.join(a+'_'+b+str(k)for a in algs for b in rings for k in range(1,9)),paircounts)
    write('occupancy','method ring pores segments n0 n1 n2 over max_sector max_total over_total any_excess',hist)
if __name__=='__main__':main()
