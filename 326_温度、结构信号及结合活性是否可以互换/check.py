"""Independent finite enumeration, runs offline with the Python standard library."""
from pathlib import Path
from itertools import permutations,combinations
import json,csv,math,hashlib,statistics
from collections import Counter

def verify():
    if not __debug__:raise RuntimeError('Run without -O')
    if Path('SHA256SUMS.txt').is_file():
        for line in Path('SHA256SUMS.txt').read_text('utf8').splitlines():
            digest,name=line.split('  ')
            assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==digest,name
    b=json.loads(Path('bounds.json').read_bytes())
    s=json.loads(Path('support.json').read_bytes())
    records=list(csv.reader(Path('counts.csv').read_text().splitlines()))[1:]
    for code,label in [('A','shared'),('B','other'),('','all')]:
        grp=[list(map(int,row[1:])) for row in records if row[0].startswith(code)]
        z=s['cohorts'][label]
        assert all(a+b+c==math.comb(p,2) for n,p,a,b,c in grp)
        assert list(map(sum,zip(*grp)))==[z['cd'],z['paired'],*z['directions']]
        assert sum(p>0 for n,p,*_ in grp)==z['paired_papers']
        rates=[a/(a+c) for _,_,a,c,_ in grp if a+c]
        assert len(rates)==z['eligible']
        assert math.isclose(statistics.mean(rates),z['equal_rate'])
        assert sum(v>.5 for v in rates)==z['more_same']
    assert len(records)==31
    maps=json.loads(Path('overlaps.json').read_bytes())
    for tag,match in maps.items():
        for group in ('all','paired','informative'):
            keys=[k for k,d,p,x,y,t in records if group=='all' or group=='paired' and int(p)>0 or group=='informative' and int(x)+int(y)>0]
            for h,g in s['overlap'][group].items():
                edges=[(i,j) for i,j in combinations(keys,2) if len(set(match[i])&set(match[j]))>=int(h)]
                assert len(edges)==g[tag]['pairs']
                components=[{v} for v in keys]
                for i,j in edges:
                    found=[t for t in components if i in t or j in t]
                    components=[t for t in components if t not in found]+[set.union(*found)]
                assert sorted(map(len,components),reverse=True)==g[tag]['components']
                if group!='all':
                    def disjoint(size):
                        return any(not any(i in chosen and j in chosen for i,j in edges) for chosen in combinations(keys,size))
                    assert next(z for z in range(len(keys),0,-1) if disjoint(z))==g[tag]['largest_disjoint']
            if group=='informative':
                top=Counter(i for k in keys for i in set(match[k]))
                shared=[i for i,w in top.items() if w==8]
                assert len(shared)==2 and all((set(shared)<=set(match[k]))==k.startswith('A') for k in match)
                assert all(set(shared).isdisjoint(match[k]) for k in match if k.startswith('B'))
    for group in s['overlap'].values():
        for k in ['1','2']:
            assert group[k]['id']==group[k]['names'] and group[k]['different_edges']==0
    r=list(csv.reader(Path('table2b.csv').read_text().splitlines()))[1:]
    a={int(v[0]):[None if k=='ND' else int(round(100*float(k))) for k in v[1:]] for v in r}
    complete=sorted(j for j,v in a.items() if None not in v)
    act=[(u[2],u[3]) for u in a.values() if u[3]!=None]
    assert len(complete)==8 and len(act)==9 and len(r)==10
    differences=[u-v for u,v in act]
    assert sum(differences)==11310 and statistics.median(differences)==1150
    assert sum(map(abs,differences))==15430
    assert b['gap']['mae']==15430/900 and b['gap']['med']==11.5
    # Unknown activity in hundredths, including every tie and its neighbors.
    stats=[]
    for q in range(10001):
        h=sorted(differences+[9340-q])
        stats.append((sum(h)/1000,(h[4]+h[5])/200,sum((x-u)*(y-v)<0 for (x,y),(u,v) in combinations(act+[(9340,q)],2))))
    for field,data in zip(('mean','median','reverse_count'),zip(*stats)):
        assert [min(data),max(data)]==b['nd'][field]
    def direct(vertices,which):
        costs=[]
        for i,j in combinations(vertices,2):
            lo,hi=sorted([a[i],a[j]],key=lambda v:v[which[0]])
            if all(lo[k]<hi[k] for k in which):costs.append(lo[3]-hi[3])
        return max([0]+costs)/200,len(costs),sum(x>0 for x in costs)
    for code,which in [('both',(0,2)),('T',(0,)),('CD',(2,))]:
        z=b['central'][code]
        assert direct(complete,which)==(z['radius'],z['comparable'],z['reverse'])
    for n in range(1,4):
        out=Counter(str(direct([v for v in complete if v not in omit],(0,2))[0]) for omit in combinations(complete,n))
        assert out==b['delete'][str(n)]
    # Completely different check: enumerate every total order, not the constraint graph.
    # Represent an ordering by a bit mask on the 28 unordered pairs.
    n=len(complete)
    V=[a[i] for i in complete]
    cd_orders=[];t_orders=[]
    pairs=list(combinations(range(n),2))
    z=[v[3] for v in V]
    weak,strict=0,0
    for j,(x,y) in enumerate(pairs):
        if z[x]>z[y]:weak|=1<<j
        if z[x]<z[y]:strict|=1<<j
    gaps=[abs(z[x]-z[y]) for x,y in pairs]
    for p in permutations(range(n)):
        ranks=[p.index(i) for i in range(n)]
        mask=sum(1<<j for j,(x,y) in enumerate(pairs) if ranks[x]<ranks[y])
        valid=all(V[i][0]-V[i][1]<V[j][0]+V[j][1] for i,j in combinations(p,2))
        if valid:t_orders.append(mask)
        # CD radius must be strictly greater than one half of any reversed gap.
        threshold=max(V[i][2]-V[j][2] for i,j in combinations(p,2))
        cd_orders.append((threshold,mask))
    assert len(t_orders)==12 and len(cd_orders)==40320
    def worst(bits):
        best=0
        while bits:
            lead=bits&-bits
            best=max(best,gaps[lead.bit_length()-1])
            bits-=lead
        return best
    table={}
    for radius,cm in cd_orders:
        if radius in table and table[radius]==0:continue
        cost=min(worst((tm&cm&weak)|(~tm&~cm&strict)) for tm in t_orders)
        table[radius]=min(table.get(radius,100000),cost)
    for q in b['stress']:
        val=min(v for k,v in table.items() if k<round(q['cd']*200))
        assert q['exact']==val/200 and q['forced']==q['exact']
    assert sorted({round(abs(u[2]-v[2])/200,2) for u,v in combinations(V,2)})==sorted(
       set(round(abs(u[2]-v[2])/200,2) for u,v in combinations(V,2)) & {t['cd'] for t in b['stress']})
    # Independently sum every possible disjoint witness set.
    for field,dx,dz,tol in [('guaranteed_mae',0,0,False),('guaranteed_mae_stress',100,500,True)]:
        edges=[(i,j,a[i][3]-a[j][3]-2*dz) for i,j in permutations(complete,2)
              if a[i][0]+tol*a[i][1]<=a[j][0]-tol*a[j][1] and a[i][2]+2*dx<=a[j][2] and a[i][3]>a[j][3]+2*dz]
        maximum=max(sum(w for u,v,w in sub) for k in range(5) for sub in combinations(edges,k)
                   if len({i for u,v,w in sub for i in (u,v)})==2*k)
        assert maximum/800==b[field]['mean_bound']
    print('PASS | 31 sources, 10001 ND values, 92 deletion sets, 40320 CD orders, 12 T orders,',len(b['stress']),'stress checks')
if __name__=='__main__':verify()
