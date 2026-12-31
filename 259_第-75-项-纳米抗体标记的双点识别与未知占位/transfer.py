from analysis import *
from itertools import accumulate
@lru_cache(None)
def prob(h,n,k):
    return F(comb(h,2)*comb(n-h,k-2),comb(n,k)) if h>=2 and k>=2 else F(0)
def data():
    for r in read('source/pores'):
        X,Y=([int(r[a+b+str(i)]) for b in ['_CR','_NR'] for i in range(1,9)]for a in algs)
        n,m=map(sum,(X,Y));k=min(n,m)
        yield int(r['GA']),int(r['G5M']),[([prob(h,n,t)for h in X],[prob(h,m,u)for h in Y])for t,u in [(n,m),(k,k)]]
def pairings(X,Y,mode):
    ii=range(8)
    if mode in ('opposite','parallel'):
        yield tuple(zip(sorted(ii,key=X.__getitem__),sorted(ii,key=Y.__getitem__,reverse=mode=='opposite')))
        return
    for sign in ([1,-1]if mode=='dihedral'else[1]):
        for off in range(1 if mode=='fixed'else 8):
            yield tuple((i,(i*sign+off)%8)for i in ii)
def costs(L):
    return [0]+list(accumulate(q[0]for q in L if q[0]>0))
def local(a,b,r,X,Y,mode):
    M={0:(0,[])}
    for perm in pairings(X,Y,mode):
        L=sorted([(Y[j]-X[i],a,b,r,i+1,j+1,X[i],Y[j])for i,j in perm],reverse=True)
        for j,v in enumerate(costs(L)):
            if j not in M or M[j][0]<v:M[j]=(v,L[:j])
    return M
def solve(groups,limit):
    # At most k incomplete sectors. All differences on a common integer scale.
    dp=[0]*(limit+1);path=[]
    for g in groups:
        best=dp[:];steps=bytearray(limit+1)
        for j,(v,_)in g.items():
            if not j:continue
            for k in range(j,limit+1):
                t=dp[k-j]+v
                if t>best[k]:best[k]=t;steps[k]=j
        path.append(steps);dp=best
    def recover(k):
        L=[]
        for g,H in zip(reversed(groups),reversed(path)):
            j=H[k];L.extend(g[j][1]);k-=j
        return sorted(L,reverse=True)
    return dp,recover
def coupled(a,b,x,y):
    M={0:(0,[])}
    for shift in range(8):
        L=[]
        for r,t in [('CR',0),('NR',8)]:
            for i in range(8):
                j=(i+shift)%8;X=x[i+t];Y=y[j+t]
                L.append((Y-X,a,b,r,i+1,j+1,X,Y))
        L.sort(reverse=True)
        for j,v in enumerate(costs(L)):
            if j not in M or M[j][0]<v:M[j]=(v,L[:j])
    return M
def main():
    Z=list(data());N=16*len(Z);summary=[];examples=[];curves=[];rates=[]
    for t,name in enumerate(['raw','equalized']):
        unit=lcm(*(x.denominator for a,b,v in Z for w in v[t] for x in w))
        A=[(a,b,[[int(x*unit)for x in w]for w in v[t]])for a,b,v in Z]
        D=sum(sum(y)-sum(x)for a,b,(x,y)in A)
        for i in range(0,101,5):
            rates.append([name,i,float(D/unit*(100-i)/N),float(D/unit*(100-2*i)/N)])
        def record(mode,scenario,P,choose):
            for loss,mul in [('compatible',1),('symmetric',2)]:
                d=D;scale=mul
                if scenario=='omit_pore':scale=1
                k=next((j for j,v in enumerate(P)if scale*v>=d),None)
                flip=next((j for j,v in enumerate(P)if scale*v>d),None)
                lo=(d-scale*P[k-1])/unit if k else ''
                hi=(d-scale*P[k])/unit if k else ''
                summary.append([name,mode,scenario,loss,D/unit,k or '',flip or '',lo,hi,100*k/(N if scenario=='sector'else len(A))if k else '',(d-scale*P[-1])/unit if scenario!='sector'else ''])
                if k:
                    L=choose(k)
                    assert len(L)==k and sum(q[0]for q in L)==P[k]
                    for j,(v,a,b,r,i,h,x,y)in enumerate(L,1):
                        examples.append([name,mode,scenario,loss,j,a,b,r,i,h,x/unit,y/unit,v/unit])
            if scenario=='sector':
                for j,w in enumerate(P):curves.append([name,mode,j,(D-w)/unit*100/N,(D-2*w)/unit*100/N])
        T=sorted([(sum(y)-sum(x),a,b,'all',0,0,sum(x),sum(y))for a,b,(x,y)in A],reverse=True)
        record('all','omit_pore',costs(T),lambda k:T[:k])
        for mode in ['fixed','parallel','opposite','cyclic','dihedral','coupled']:
            groups=[local(a,b,r,x[j:j+8],y[j:j+8],mode)for a,b,(x,y)in A for r,j in [('CR',0),('NR',8)]]
            L=sorted([max(groups[i].get(1,(0,[]))[1]+groups[i+1].get(1,(0,[]))[1])for i in range(0,len(groups),2) if 1 in groups[i] or 1 in groups[i+1]],reverse=True)
            if mode=='coupled':
                groups=[coupled(a,b,x,y)for a,b,(x,y)in A]
                L=sorted([g[1][1][0]for g in groups if 1 in g],reverse=True)
            record(mode,'one_per_pore',costs(L),lambda k:L[:k])
            limit=1500 if t==0 else 650
            if mode in ('fixed','parallel','opposite')or t==0:
                V=sorted([q for g in groups for q in g[len(g)-1][1]],reverse=True)
                P=costs(V)[:limit+1];choose=lambda k:V[:k]
            else:P,choose=solve(groups,limit)
            assert P[-1]>D
            record(mode,'sector',P,choose)
    write('tipping','type orientation scenario measure gain_total first_zero_or_below first_below before after percent floor_after_all_useful',summary)
    write('witness','type orientation scenario measure step GA G5M ring GA_sector G5M_sector GA_weight G5M_weight erased',examples)
    write('sensitivity','type orientation incomplete compatible_pp symmetric_pp',curves)
    write('random','type incomplete_pct compatible_pp symmetric_pp',rates)
if __name__=='__main__':main()
