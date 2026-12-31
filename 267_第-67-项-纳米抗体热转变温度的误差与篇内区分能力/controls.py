"""Historical side comparison. Cross-label contrasts stay within reconstructed test fold."""
from cube import *
def summarize(d):
    a=aggregate(d,[z['n']for z in d])
    return {k:v for k,v in a.items() if k not in ('n','blocks','papers')}
def run():
    rows=read('source/internal')
    groups=[]; folds=[]; reps=[]; totals=[]
    for scope in ['doi','extended','all619']:
        for k in range(1,9):
            for rep in range(1,4):
                before=f'a{rep}_{k}';after=f'b{rep}_{k}';F=f'f{rep}'
                for f in ('0','1','2'):
                    g=grouping([r for r in rows if r[F]==f and (scope=='all619'or r['group']!='M3')],unknown=scope!='doi')
                    active=sum(g.values(),[])
                    identity=dict(scope=scope,k=k,repeat=rep,fold=f)
                    part=[]
                    for key,r in g.items():
                        q=compare(vec(r,'target'),vec(r,before),vec(r,after))
                        groups.append({**identity,'group':key,'n':len(r),**q})
                        part.append(dict(n=len(r),**q))
                    attrib=[v for _,mode,d in cube(active,before,after)if mode=='rows'for v in effects(d)]
                    p=summarize(part)
                    v,u,w=[avg(item[i]for item in attrib) for i in [1,2,3]]
                    assert abs(p['gain']-v-u-w)<1e-8
                    folds.append({**identity,'n':len(active),'blocks':len(g),**p,'V':v,'G':u,'R':w})
                fs=folds[-3:]
                reps.append(dict(scope=scope,k=k,repeat=rep,n=sum(z['n']for z in fs),blocks=sum(z['blocks']for z in fs)))
                reps[-1].update(summarize([{a:b for a,b in h.items()if a not in identity}for h in fs]))
            by=[{a:b for a,b in h.items()if a not in identity}for h in reps[-3:]]
            total=aggregate(by,[1,1,1])
            totals.append(dict(scope=scope,k=k,nmin=min(z['n']for z in by),nmax=max(z['n']for z in by),**{j:x for j,x in total.items()if j not in ('n','blocks')},lo=min(z['gain']for z in by),hi=max(z['gain']for z in by)))
    for name,table in zip(['blocks','folds','repeats','control'],[groups,folds,reps,totals]):out(name,table)
if __name__=='__main__':run()
