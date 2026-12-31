"""All compatible weak rankings with half-unit rounding, retaining ties."""
from context_shift import *
def signs(v):return tuple(sign(x-y)for x,y in combinations(v,2))
def weak(g,pos):
    n=len(g);c={0:5,1:3,2:4}[pos]
    spans=[(r[pos]-r[c],r[pos]+r[c])for r in g]
    # Endpoints n+1 steps apart preserve all weak orders.
    code={x:i*(n+1)for i,x in enumerate(sorted({x for e in spans for x in e}))}
    z=[(code[x],code[y])for x,y in spans];w=[None]*n
    def extend(left,t):
        if not left:yield signs(w);return
        upper=min(z[j][1]for j in left)
        if t>upper:return
        cand=[j for j in left if z[j][0]<=upper]
        for k in range(1,len(cand)+1):
            for block in combinations(cand,k):
                value=max(t,max(z[j][0]for j in block))
                for j in block:w[j]=value
                yield from extend(tuple(j for j in left if j not in block),value+1)
    return set(extend(tuple(range(n)),0))
def val(x,y):return sum(1+a*b for a,b in zip(x,y))
def exact(g):
    A,B,C=[weak(g,p)for p in (0,1,2)]
    results=[set(),set(),set(),set()]
    for x,y,z in product(A,B,C):
        a,b=val(x,y),val(x,z);c=val(y,z)
        for k,v in enumerate([a,b,a-b,c]):results[k].add(v)
    return [len(A),len(B),len(C)],results
def lower(x,y):
    def relation(i,r):
        a,b=x[i]-y[i],x[r]+y[r]
        return [v for v,cond in [(-1,a<b),(0,abs(a)<=b),(1,a>-b)] if cond]
    return min(1+i*j for i,j in product(relation(0,5),relation(1,3)))
def minsubset(data,m):
    n=len(data);cost=[[lower(x,y)for x in data]for y in data]
    best=2*math.comb(m,2)+1;proved=best
    def walk(indices,first,value):
        nonlocal best,proved
        if value>=proved:return
        if len(indices)==m:
            best=min(best,value)
            s=[data[i]for i in indices]
            achieved=min(val(x,y)for x,y in product(weak(s,0),weak(s,1)))
            proved=min(proved,achieved)
            return
        for j in range(first,n-m+len(indices)+1):
            walk(indices+[j],j+1,value+sum(cost[j][i]for i in indices))
    walk([],0,0)
    return best,proved
def run():
    report=[];tab=[]
    for method in ('standard','standard_only','merged','merged_alt'):
        d=rows(method);g=[r for r in d if r[2]!=None]
        orders,res=exact(g)
        best,proved=minsubset(d,len(g))
        out=[method,len(g),*orders]
        for k,s in zip(('first','second','delta','between'),res):
            out.extend([half(min(s)),half(max(s))])
            tab.extend([method,k,half(t)]for t in sorted(s))
        out.extend([half(best),half(proved)])
        report.append(out)
        print(*out)
    put('rounding','method common orders_kd orders_first orders_second first_low first_high second_low second_high delta_low delta_high between_low between_high subset_relax subset_min',report)
    put('rounded_support','method metric score',tab)
if __name__=='__main__':run()
