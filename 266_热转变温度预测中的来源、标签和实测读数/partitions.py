"""Use additivity of outer-group losses to score every set partition."""
from analysis import *
from functools import lru_cache
def partitions(n,g):
    def visit(i,k):
        if k>g or k+n-i<g:return
        if i==n:
            yield tuple(a);return
        for b in range(min(g,k+1)):
            a[i]=b
            yield from visit(i+1,max(b+1,k))
    a=[0]*n
    yield from visit(0,0)
def signatures(groups,sizes):
    return tuple(sorted(map(len,groups))),tuple(sorted(sum(sizes[i]for i in t) for t in groups)),tuple(sorted((len(t),sum(sizes[i]for i in t))for t in groups))
def batches(vec):
    a=defaultdict(list)
    for i,g in enumerate(vec):a[g].append(i)
    return tuple(sorted(tuple(t)for t in a.values()))
def shortcut(d,cell):
    coeff=Counter()
    for path in permutations(range(4)):
        bits=sum(1<<i for i in path[:path.index(1)])
        coeff[0,bits]+=1
        if abs(path.index(1)-path.index(2))==1:coeff[1,bits]+=1
    y,w=d['Y'],d['w'];orders=[]
    for r in d['r']:
        by=[defaultdict(list),defaultdict(list)]
        for side in (0,1):
            for i in r[side]:by[side][cell[i]].append(i)
        orders.append((r,by))
    @lru_cache(None)
    def cost(group):
        ans=[0]*4
        for r,by in orders:
            pos=[[k for k,i in enumerate(o)if cell[i]in group]for o in r]
            if pos[0]==pos[1]:continue
            for side in (0,1):
                seq=[cell[r[side][j]]for j in pos[side]]
                for local in (0,1):
                    it={j:iter(by[local][j])for j in group}
                    ids=[next(it[q])for q in seq]
                    for z,v in enumerate(d['v']):
                        a=b=0;bits=z+side*4+local*8
                        for i,j,k in zip(ids,*pos):
                            t=abs(y[i]-v[j])-abs(y[i]-v[k])
                            a+=t;b+=w[i]*t
                        for l in [0,1]:
                            ans[l]+=a*coeff[l,bits]
                            ans[2+l]+=b*coeff[l,bits]
        return tuple(ans)
    den=[m*n*len(orders)for m in d['den']for n in (24,12)]
    return lambda groups:tuple(map(sum,zip(*(cost(t)for t in groups)))),den
def summary(name,rule,x0,s,units,total):
    for j,(weight,mode)in enumerate(product(['rows','papers'],['free','joint'])):
        u=units[j];a=x0[j];q=sorted(t[j]for t in s);n=len(q)
        reach=sum(x>=a for x in q);hits=sum(x==a for x in q)
        yield dict(sample=name,rule=rule,weight=weight,mode=mode,n=n,observed=a/u,lo=q[0]/u,p025=q[ceil(n*.025)-1]/u,median=(q[(n-1)//2]+q[n//2])/(2*u),p975=q[ceil(n*.975)-1]/u,hi=q[-1]/u,ge=reach,equal=hits,prop=reach/n,majority=sum(2*x>total[j] for x in q))
def run():
    ref=[];distrib=[]
    for name in ['archive','cd','dye']:
        r=scope(name);d=part(r)
        codeset=sorted(set(zip(d['paper'],d['method'])))
        cell=indexed(list(zip(d['paper'],d['method'])))
        sizes=Counter(cell)
        fast,units=shortcut(d,cell)
        observed=batches([m for p,m in codeset])
        x0=fast(observed)
        num=gain(d)
        total=[x*m*len(d['r']) for x in num for m in [24,12]]
        groups=defaultdict(list)
        sig=signatures(observed,sizes)
        if name=='archive':
            for v in partitions(len(codeset),4):
                sets=batches(v);values=fast(sets);sh=signatures(sets,sizes)
                groups['four'].append(values)
                for j,label in enumerate(['paper_counts','row_counts','both']):
                    if sig[j]==sh[j]:groups[label].append(values)
            assert list(map(len,[groups['four'],groups['paper_counts']]))==[7770,1890]
        else:
            ms=[m for p,m in codeset if p!='D04']
            for q in sorted(set(permutations(ms))):
                it=iter(q);v=[m if p=='D04'else next(it)for p,m in codeset]
                sets=batches(v);val=fast(sets);groups['others_fixed_counts'].append(val)
                if sig[2]==signatures(sets,sizes)[2]:groups['others_both'].append(val)
            assert len(groups['others_fixed_counts'])==840
        for rule,a in groups.items():
            ref.extend(summary(name,rule,x0,a,units,total))
            for j in [0,2]:
                for val,cnt in sorted(Counter(v[j]for v in a).items()):
                    distrib.append([name,rule,'rows'if j==0 else 'papers',val,units[j],val/units[j],cnt])
    out('partition',ref)
    write('frequency','sample rule weight numerator denominator M count',distrib)
def local():
    ref=[]
    for name in ['cd','dye']:
        rows=scope(name);ids=[i for i,r in enumerate(rows)if r['paper']=='D04']
        size=sum(rows[i]['label']=='DSF'for i in ids)
        stats=defaultdict(list)
        actual={}
        for sel in combinations(ids,size):
            r=[dict(x) for x in rows]
            for i in ids:r[i]['label']='DSF'if i in sel else 'CD'
            for first in 'MP':
                z=part(r);h,c=codes(z,first)
                by=[0,0]
                for o in z['r']:
                    for j,loss in enumerate(zip(*score(z,h,c,o))):
                        by[j]+=sum(v[1 if first=='M'else 2]for seq,v in effects(loss))
                for j,wt in enumerate(['rows','papers']):
                    key=first,wt
                    stats[key].append(by[j])
                    if r==rows:actual[key]=by[j]
        for (first,wt),v in stats.items():
            a=actual[first,wt];u=z['den'][wt=='papers']*24*len(z['r'])
            ref.append(dict(sample=name,first=first,weight=wt,n=len(v),observed=a/u,lo=min(v)/u,hi=max(v)/u,lt=sum(t<a for t in v),equal=v.count(a),gt=sum(t>a for t in v)))
    out('within',ref)
if __name__=='__main__':run();local()
