"""Simultaneous and pairwise certificates, full post-selection ledger."""
from bank import *
def pretty(d):return '|'.join(k+'='+str(v)for k,v in sorted(d.items()))
tri=['N18','N31','N11']
wr=[];tr=[];cov=[];details=[];assign=[]
for use in ('raster','vector'):
 for e in (F(0),F(1,2),F(1),F(2)):
    t=tab(use,e)
    samples={'complete':t}
    if not e:
        samples.update({g:{r:d for r,d in t.items() if r.startswith(g)}for g in 'NP'})
        for h in ['partial','restore']:samples[h]=tab(use,e,'ABCD',h)
    for tag,whole in samples.items():
        G=network(whole)
        for y in ([F(5,4),F(3,2),F(2),F(3),F(5),F(10)] if tag=='complete'and (not e or e==1)else [F(2)]):
            best,c=maximum(G,y)
            count=len(best)
            cov.append([use,e,tag,'possible',len(G),y,count,len(G)-count,pretty(c),'|'.join(sorted(best))])
        if tag=='complete' and e:
            G=network(t,'guaranteed');best,c=maximum(G,F(2))
            cov.append([use,e,tag,'guaranteed',len(t),2,len(best),len(t)-len(best),pretty(c),'|'.join(sorted(best))])
        opt=radius(network(whole))
        wr.append([use,e,tag,len(whole),fmt(opt[0]),*opt[1:]])
    triad={i:t[i]for i in tri}
    for m in ('possible','guaranteed'):
        for grp in ['AC','AD','CD','ACD']:
            opt=radius(network(sub(triad,grp),m));tr.append([use,e,m,grp,fmt(opt[0]),*opt[1:]])
    for a,b in combinations('ABCD',2):
        G=network(sub(t,a+b))
        details.append([use,e,a+b,fmt(radius(G)[0]),len(maximum(G,F(2))[0])])
    if use=='vector':
        other=tab('raster',e)
        for k,v in other.items():
            for grp in ('AC','BD'):
                possible=[i for i,row in t.items()if all(max(v[j][0],row[j][0])<=min(v[j][1],row[j][1])for j in grp)]
                if e==1:assert possible==[k]
                assign.append([e,k,grp,len(possible),'|'.join(possible)])
write('full','read width scope n F product length cycle',wr)
write('triple','read width mode columns F product length cycle',tr)
write('consensus','read width scope mode n limit maximum omitted multipliers witness',cov)
write('pair_fit','read width columns F count_at_two',details)
write('matching','width id axes n candidates',assign)
print('Consensus',len(cov),'cases')
