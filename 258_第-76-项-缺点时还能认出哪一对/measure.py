"""Predeclared geometry and distribution summaries. Input derived solely from published numeric tables."""
from coordinates import *
from scipy.spatial.distance import cdist
levels=[2,3,4,5,7.5,10]
def predictions():
    d=defaultdict(list)
    for q in read('source/points'):
        d[q['sample'],int(q['id']),q['method']].append([float(q[k]) for k in ['u','v']])
    return d
@lru_cache(None)
def weights(n,k):
    v=np.array([1-comb(n-t,k)/comb(n,k) for t in range(n+1)])
    return v,np.diff(v)
def hit(q,k,r=5):
    b=(q<r).sum(axis=1)
    return (b>0).astype(float),weights(q.shape[1],k)[0][b]
def mean(x):
    return float(x.mean())if x.size else ''
def area(q,k):
    v=np.maximum(1-np.sort(q,axis=1)/5,0)
    return mean(v[:,:1]) if q.shape[1] else 0.,float(np.dot(v.mean(axis=0),weights(q.shape[1],k)[1]))
def kernel(d,L):
    return float(np.exp(d*(-.5/L**2)).mean())
def power(X,P,k,L):
    d=cdist(P,P,'sqeuclidean');c=kernel(cdist(P,X,'sqeuclidean'),L);n=len(P)
    h=kernel(d,L)
    hsmall=1/k+(k-1)/k*((n*h-1)/(n-1)) if n>1 else 1.
    return 2*c-h,2*c-hsmall
def stage(s,D):
    G=[];H=[];K=[];Z=[]
    for i,f,X,e,V,tr,Y in recover(s):
        if tr is None or tr[-1].max()>=.05:continue
        late=f>=15000;g=f[late];W=Y[late]
        if not len(g):continue
        P=[np.asarray(D[s,i,a],float).reshape(-1,2) for a in algs]
        k=min(map(len,P));n,m=map(len,P)
        spans=(g-15000)*3//25000
        assert np.max(spans)<=2 and min(g)>=15000 and max(f[e])<15000
        c=V.mean(axis=0);ns=np.bincount(g)[g].astype(float)
        for a,p in zip(algs,P):
            q=cdist(W,p)
            turn=(p-c)@np.array([[0,1],[-1,0]])+c
            L=cdist(W,turn)
            A=cdist(V,p);raw,t=hit(q,k);cnt=np.stack([(q[spans==b]<5).any(axis=0)for b in range(3)]).sum(axis=0)
            summary=[]
            for h in levels:summary.extend(map(mean,hit(q,k,h)))
            summary.extend(area(q,k))
            for d in (A,L):summary.extend(map(mean,hit(d,k)))
            summary.extend([float(np.average(u,weights=1/ns))for u in (raw,t)])
            for b in range(3):summary.extend([mean(u[spans==b]) for u in (raw,t)])
            G.append([s,i,a,n,m,k,len(V),len(W),len(np.unique(g)),*summary])
            H.append([s,i,a,len(p),*[int((cnt>=j).sum())for j in [1,2,3]],int(all((spans==j).any()for j in range(3)))])
            for j,v in enumerate(p):Z.append([s,i,a,j+1,int(cnt[j]),int((q[:,j]<5).sum()),float(q[:,j].min())])
        if k:
            EV=cdist(V,W,'sqeuclidean');EE=cdist(V,V,'sqeuclidean')
            for r in [2.5,5.,10.]:
                emp=2*kernel(EV,r)-kernel(EE,r)
                cent=2*kernel(cdist(c[None,:],W,'sqeuclidean'),r)-1
                K.append([s,i,r,n,m,k,*power(W,P[0],k,r),*power(W,P[1],k,r),emp,cent])
    return G,H,K,Z
def main():
    D=predictions();A=[];B=[];C=[];Z=[]
    for s in batches:
        a,b,c,z=stage(s,D)
        A.extend(a);B.extend(b);C.extend(c);Z.extend(z)
        print(s,len(a)//2,len(c)//3,len(z),flush=True)
    head='sample id method GA G5M k input late frames '
    head+=' '.join(p+v for v in ['2','3','4','5','7p5','10','area','early','turned','frame','part1','part2','part3']for p in ['raw_','even_'])
    write('source/coverage',head,A)
    write('source/reverse','sample id method count supported twice thrice all_parts',B)
    write('source/kernel','sample id width GA G5M k A EA B EB empirical center',C)
    write('source/repeats','sample id method index parts rows nearest',Z)
if __name__=='__main__':main()
