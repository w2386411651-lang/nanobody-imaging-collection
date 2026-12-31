"""Necessary matching constraints under a hypothetical finite reference envelope."""
from real import *
from itertools import combinations
def run():
    D=read('source/extremes')
    A=max(float(r['distance'])for r in D if r['type']=='pair')
    B=min(float(r['distance'])for r in D if r['type']=='other')
    assert all(abs(hypot(float(r['x1'])-float(r['x2']),float(r['y1'])-float(r['y2']))-float(r['distance']))<1.e-10 for r in D)
    keys,data,I,seg,S=load();C=defaultdict(Counter);rows=[];items=[];lower=[]
    for m in algs:
        for i,j in sorted({(k[1],k[2])for k in keys if k[0]==m}):
            for ring in ['CR','NR']:
                key=(m,i,j,ring);g=data[key,12];P,_=pairs(g)
                V=tuple(sorted(g));n=len(V)
                dist={(a,b):abs(g[a]-g[b])for a,b in combinations(V,2)}
                req={p:(B-d)/2 for p,d in dist.items()}
                tog={p:(d-A)/2 for p,d in dist.items()}
                rad={p:critical(g,*p)[0][0]for p in P}
                def check(Z,e,first=True):
                    # Every retained singleton or doubleton uses one of eight slots.
                    need=set();taken=set()
                    for p in combinations(Z,2):
                        if req[p]>e:
                            if tog[p]>e or not taken.isdisjoint(p):return []
                            taken.update(p);need.add(p)
                    ans=[]
                    def visit(free,U):
                        if len(U)+(len(free)+1)//2+len(need)>8:return
                        if not free:
                            ans.append(need|{p for p in U if len(p)==2})
                            return
                        a=free[0]
                        visit(free[1:],U+[(a,)])
                        if first and ans:return
                        for h in range(1,len(free)):
                            p=(a,free[h])
                            if tog[p]<=e:
                                visit(free[1:h]+free[h+1:],U+[p])
                                if first and ans:return
                    visit(tuple(x for x in Z if x not in taken),[])
                    return ans
                events=sorted({0.}|{x for x in (*req.values(),*tog.values())if x>0})
                lo=-1;hi=len(events)-1
                assert n<=16 and check(V,events[hi])
                while hi>lo+1:
                    mid=(lo+hi)//2
                    if check(V,events[mid]):hi=mid
                    else:lo=mid
                floor=events[hi]
                lower.append([*key,n,floor,events[lo] if lo>=0 else ''])
                for e in steps:
                    assert all(abs(v-e)>1e-8 for v in (*req.values(),*tog.values()))
                    lists=check(V,e,False)
                    assert bool(lists)==(floor<=e)
                    if lists:
                        drop=0;ever=set.union(*lists);always=set.intersection(*lists)
                        assert all(len(t)>=n-8 and len(set(x for p in t for x in p))==2*len(t)for t in lists)
                    else:
                        drop=next(h for h in range(1,n+1)if any(check(z,e)for z in combinations(V,n-h)))
                    u=Counter()
                    u['rings']=1;u['points']=n;u['fail']=int(not lists);u['drop']=drop;u['pairs']=len(P)
                    for p in P:
                        mode='failed' if not lists else 'must' if p in always else 'never' if p not in ever else 'maybe'
                        stable=int(rad[p]>e)
                        if stable:assert mode in ('failed','must')
                        u[mode]+=1;u['robust']+=stable;u['on_fail']+=int(stable and not lists)
                        items.append([*key,e,*p,stable,mode])
                    C[m,e].update(u)
                    rows.append([*key,e,n,len(lists),drop,len(P),u['failed'],u['must'],u['maybe'],u['never'],u['robust'],u['on_fail']])
    H='rings points fail drop pairs failed must maybe never robust on_fail'
    write('compatibility','method eps '+H,[[m,e]+[c[k] for k in H.split()]for (m,e),c in C.items()])
    write('relaxation','method GA G5M ring n minimum_eps previous_event',lower)
    write('possibilities','method GA G5M ring eps a b robust status',items)
    write('constraints','method GA G5M ring eps n assignments drop pairs failed must maybe never robust on_fail',rows)
if __name__=='__main__':run()
