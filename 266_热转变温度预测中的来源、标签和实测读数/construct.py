"""Optional proof search. Requires SciPy and NumPy. Does not alter the supplied proofs.
Use certificate.py for the portable integer verification of the delivered proof."""
from analysis import *
import scipy.optimize as so, numpy as np
from functools import lru_cache
def solve(d,p):
    ids=[i for i,s in enumerate(d['paper'])if s==p]
    n=len(ids);m=1<<n
    A=((np.arange(m)[:,None]>>np.arange(n))&1)
    G=np.zeros(m,dtype=np.int64)
    for o in d['r']:
        zs=np.zeros((n,n),np.int64)
        for a,b,r in product((0,1),repeat=3):
            v=np.array([d['v'][a][i]for i,j in enumerate(o[b])if j in ids])
            y=np.array([d['Y'][i]for i in o[r]if i in ids])
            cnt=6 if a==b==r else 2
            err=np.abs(v[:,None]-y[None,:])
            zs+=cnt*(np.diag(err)[:,None]-err.T if not r else err-np.diag(err)[None,:])
        pairs=[np.nonzero(A[:,[ids.index(j)for j in z if j in ids]])for z in o]
        G+=np.bincount(pairs[0][0],zs[pairs[0][1],pairs[1][1]],minlength=m).astype(np.int64)
    assert G[0]==G[-1]==0
    def cert(min_size):
        allow=A.sum(1)>=min_size
        res=so.linprog(np.ones(n),-A[allow],-G[allow],bounds=(None,None),method='highs')
        assert res.success
        v=[F(x).limit_denominator(100000) for x in res.x]
        scale=lcm(*[z.denominator for z in v]);v=np.array([int(z*scale)for z in v],np.int64)
        gap=A@v-G*scale
        assert min(gap[allow])==0
        tight=np.flatnonzero((gap==0)&allow)
        @lru_cache(None)
        def best(z,k):
            if z==0:return ()
            if k==0:return None
            bit=z&-z
            for i in tight[((tight&bit)>0)&((tight&z)==tight)][::-1]:
                sol=best(z^int(i),k-1)
                if sol!=None:return (int(i),)+sol
        for K in range(1,n+1):
            hit=best(m-1,K)
            if hit!=None:break
        return int(sum(v)),scale,len(hit)if hit else 0,' '.join(map(str,v)),' '.join(map(str,hit or ()))
    return cert(1),cert(2)
def produce():
 rows=[]
 for name in ['all']+sorted(set(t['paper']for t in E)):
    d=part([r for r in E if r['paper']!=name])
    for p in sorted(set(d['paper'])):
        sets=solve(d,p)
        for j,(num,den,n,prices,parts)in enumerate(sets,1):
            if n==0 or n>4:print('check',name,p,j,num,den,n)
            rows.append([name,p,j,num,den,n,prices,parts])
 write('candidate_proofs','omit paper min_size total scale blocks prices masks',rows)
if __name__=='__main__':produce()
