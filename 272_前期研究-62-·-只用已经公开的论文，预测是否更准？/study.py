from common import *

def study():
    z=roll();targets={a.p.id for a in z}
    assert len(z)==10 and len(MAIN)==15
    save('chronology',[t.detail()for t in z])
    rows=[]
    def tab(k,q):
        if q and any(t.h for t in q):rows.append(summary(k,q))
    tab('past',z);tab('same_targets_loo',loo(targets=targets));tab('all_loo',loo())
    for i in range(3,9):tab('warm'+str(i),roll(k=i))
    for k in ['year','indexed','issue']:
        tab(k,roll(order=k));tab(k+'_same',roll(order=k,targets=targets))
    for k in [True,False]:tab('inside' if k else 'outside',[t for t in z if t.inside==k])
    auth=[]
    for j,k in enumerate(['ids','names']):
        for p in MAIN:
            q=past(p,MAIN);t=[a for a in q if LINK[frozenset([p.id,a.id])][j]==0]
            auth.append(dict(method=k,id=p.id,past=len(q),unlinked=len(t),distinctX=len(set(a.x for a in t)),
                        usable5=int(len(t)>=5 and len(set(a.x for a in t))>1)))
        for m in [2,5]:
            r=roll(k=m,overlap=j)
            tab(k+str(m),r)
            tab(k+str(m)+'_same_unrestricted',roll(k=m,targets={a.p.id for a in r}))
    save('unlinked',auth)
    for t in PLUS:tab('add_'+t.id,roll(MAIN+[t]))
    tab('add_old',roll(MAIN+[ALL[v] for v in ('P27','P','L')]))
    tab('add_all',roll(MAIN+PLUS))
    tab('add_all_same',roll(MAIN+PLUS,targets=targets))
    for p in MAIN:
        if p.id in targets:tab('skip_score_'+p.id,[t for t in z if t.p!=p])
        tab('drop_source_'+p.id,roll([v for v in MAIN if v!=p]))
    save('scores',rows)
    rules={'mean':lambda a:a.base,'line':lambda a:a.line,'half':lambda a:(a.line+a.base)/2,
        'clip':lambda a:max(0,min(100,a.line)),
        'median':lambda a:median(t.y for t in a.train),
        'recent5':lambda a:avg(t.y for t in a.train[-5:])}
    checks=[]
    for key,fn in rules.items():
        err=[abs(t.p.y-fn(t)) for t in z]
        checks.append(dict(rule=key,n=len(z),rmse=sqrt(avg(u*u for u in err)),mae=avg(err),
          wins=sum(e<abs(t.e)for e,t in zip(err,z)),ties=sum(e==abs(t.e)for e,t in zip(err,z)),
          delta=avg(e**2-t.e**2 for t,e in zip(z,err))))
    save('controls',checks)
    for r in rows:
        if 'drop_'not in r['test']and 'skip_'not in r['test']:
            print(r['test'],r['n'],'d',fmt(r['delta']),'dhalf',fmt(r['half']),'root',fmt(r['root']))
    for k in ['drop_source','skip_score']:
        q=[r for r in rows if r['test'].startswith(k)]
        print(k,[(j,fmt(min(r[j] for r in q)),fmt(max(r[j]for r in q)),sum(r[j]<0 for r in q)) for j in ('delta','half','root')])
    print('range intersection for positive improvement',fmt(min(r['root']for r in rows)))
if __name__=='__main__':study()
