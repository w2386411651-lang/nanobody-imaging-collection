"""Sharp strict-order agreement bounds with intervals. Independent reference in independent.py."""
from comparison import *
from triplicate import _relations
def inputs(bg,rd):
    g=quantitative('I');a=[];b=[]
    for z in g:
        ea=Q(1,10**12)*(1+bg)*rd
        a.append((signal(z,bg),ea,z['s_signal']+bg*z['s_background']+ea))
        b.append((-z['kd'],rd*z['kd_round'],z['kd_sd']+rd*z['sd_round']))
    return a,b
def gap(u,v):return (u[0]-v[0]-u[1]-v[1])/(u[2]+v[2])
def prec(axis,sq,weak=False):
    def test(x,y):
        v=gap(y,x)
        return v>0 and (v*v>sq if weak else v*v>=sq)
    return [sum(1<<i for i,x in enumerate(axis)if i!=j and test(x,y)) for j,y in enumerate(axis)]
def orders(P):
    n=len(P);g=(1<<n)-1;flags=[[0]*n for _ in P]
    for k,(i,j) in enumerate(combinations(range(n),2)):flags[i][j]=1<<k
    @lru_cache(None)
    def bits(mask,j):return sum(f for i,f in enumerate(flags[j])if mask>>i&1)
    def run(mask,u):
        if mask==g:yield u;return
        for j,v in enumerate(P):
            if mask>>j&1 or v&~mask:continue
            yield from run(mask|1<<j,u|bits(mask,j))
    return list(run(0,0))
def acyclic(P,mask):
    while mask:
        i=next((j for j,z in enumerate(P)if mask>>j&1 and not z&mask),None)
        if i is None:return False
        mask^=1<<i
    return True
def union(P,R):return [p|r for p,r in zip(P,R)]
def conflict(P,R):
    def signij(A):return (A[j]>>i&1)-(A[i]>>j&1)
    red=[];green=[]
    for i,j in combinations(range(len(P)),2):
        v=signij(P)*signij(R)
        if v<0:red.append((i,j))
        if v>0:green.append((i,j))
    U=union(P,R)
    L=[m.bit_count()for m in range(1<<len(P))if acyclic(U,m)]
    rm=len(P)-max(L)
    assert rm==cover(red)
    return len(red),len(green),rm,L.count(max(L))
def robust(a,b,pop):
    if a[0]<b[0]:a,b=b,a
    d=a[0]-a[2]-b[0]-b[2]
    if d<=0:return False,False,False
    r,s=[(max(0,x[1]-x[3]),x[1]+x[3])for x in (a,b)]
    cand=list(product(r,s))
    left=max(r[0],s[0]);right=min(r[1],s[1])
    if left<=right:cand.extend([(left,left),(right,right)])
    scale=Q(3,2)if pop else 1
    vals=[_relations(d,max(x,y)**2*scale,min(x,y)**2*scale) for x,y in cand]
    return [all(z[i]>0 for z in vals)for i in [4,3,0]]

def main():
    sums=[];hist=[];knots=[];tri=[]
    for bg,rd in product([0,1],repeat=2):
        a,b=inputs(bg,rd)
        cut=max(min(gap(x,y),gap(w,v))for (x,v),(y,w)in permutations(zip(a,b),2))
        ev=sorted({r for ax in (a,b)for u,v in permutations(ax,2)if(r:=gap(u,v))>0})
        for v,t in enumerate(ev):
            t2=(t+ev[v+1])/2 if v+1<len(ev)else t+1
            for k in (t,t2):
                assert (k>cut)==acyclic(union(prec(a,k*k),prec(b,k*k)),2047)
        knots.append([bg,rd,cut,round(float(cut),10),len(ev)])
        for name,sq in [('half',Q(1,4)),('one',Q(1)),('sample',Q(4,3)),('population',Q(2)),('two',Q(4))]:
            A,B=prec(a,sq),prec(b,sq)
            strict=conflict(A,B)
            weak=conflict(prec(a,sq,True),prec(b,sq,True))
            n,m=orders(A),orders(B)
            z=Counter((i^j).bit_count()for i in n for j in m)
            assert min(z)>=strict[0]and max(z)<=55-strict[1]
            assert len(z)==max(z)-min(z)+1
            hist.extend((bg,rd,name,q,z[q])for q in sorted(z))
            sums.append((bg,rd,name,sq,*weak,*strict,len(n),len(m),min(z),max(z)))
    put('intervals','subtract rounding width squared forced_reverse forced_agree remove_weak sets_weak strict_reverse strict_agree remove_strict sets_strict orders_x orders_y min_discordance max_discordance',sums)
    put('breakpoint','subtract rounding infimum decimal tested_breakpoints',knots)
    put('histogram','subtract rounding width discordance order_combinations',hist)
    g=quantitative('I')
    for pop,rd in product([0,1],repeat=2):
        def classes(r,s):
            x,y=[(z['signal'],z['s_signal'],rd*Q(1,10**12),rd*Q(1,10**12))for z in (r,s)]
            u,v=[(-z['kd'],z['kd_sd'],rd*z['kd_round'],rd*z['sd_round'])for z in (r,s)]
            return tuple(int(a and b)for a,b in zip(robust(x,y,pop),robust(u,v,pop)))
        for orient in [1,-1]:
            t=[classes(x,y)for x,y in combinations(g,2)if direction(x,y)==orient]
            tri.append((pop,rd,orient,len(t),*map(sum,zip(*t))))
    put('majority','population rounding mean_direction pairs both_majority both_paired both_unanimous',tri)
if __name__=='__main__':main()
