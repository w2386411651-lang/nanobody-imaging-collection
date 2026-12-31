"""Anonymous numerical score comparisons. Standard library."""
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations,permutations
from statistics import fmean as avg
from math import fsum,sqrt
import csv
root=Path(__file__).resolve().parent
def read(name):
    with (root/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def fmt(x):return ('0' if abs(x)<1e-10 else format(x,'.11g')) if isinstance(x,float) else str(x)
def write(name,head,vals):
    with (root/(name+'.csv')).open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split())
        for r in vals:
            assert len(head.split())==len(r),r
            w.writerow(map(fmt,r))
E=read('source/external')
def grouping(rows=E,floor=2,unknown=False):
    g=defaultdict(list)
    for r in rows:
        if unknown or r['group'][0]=='D':g[r['group']].append(r)
    return {k:g[k] for k in sorted(g)if len(g[k])>=floor}
G=grouping()
assert len(G)==9 and sum(map(len,G.values()))==65
cases={'main':G,'doi':grouping(floor=1),'no_preprints':grouping([r for r in E if r['group']not in ('D13','D14')]),'no_link':grouping([r for r in E if r['linked']=='0']),'linked':grouping([r for r in E if r['linked']=='1']),'with_tags':grouping(unknown=True,floor=1),'pooled_main':{'all':sum(G.values(),[])},'pooled83':{'all':E}}
cases.update({'omit_'+k:{s:r for s,r in G.items()if s!=k}for k in G})
def mae(y,p):return avg(abs(x-z)for x,z in zip(y,p))
def hybrid(y,order,values):
    """Use one vector's weak ordering to receive the other's sorted values."""
    blocks=defaultdict(list)
    for x,r in zip(y,order):blocks[r].append(x)
    v=sorted(values);lo=mid=hi=0.;n=0
    for k in sorted(blocks):
        h=sorted(blocks[k]);m=len(h);a=v[n:n+m]
        lo+=mae(h,a)*m
        hi+=mae(h,reversed(a))*m
        mid+=fsum(abs(t-u)for t in h for u in a)/m
        n+=m
    return [z/n for z in [lo,mid,hi]]
def single(y,p):
    u=sorted(y);v=sorted(p)
    raw=mae(y,p);best=mae(u,v);worst=mae(u,reversed(v))
    null=avg(abs(a-b)for a in y for b in p)
    flat=avg(abs(x-avg(p))for x in y)
    pairs=[(yi-yj,pi-pj) for (yi,pi),(yj,pj) in combinations(zip(y,p),2)]
    zero=avg(abs(d) for d,a in pairs)if pairs else 0
    diff=avg(abs(d-a) for d,a in pairs)if pairs else 0
    matches=[.5 if a==0 else int(d*a>0)for d,a in pairs if d]
    return dict(mae=raw,best=best,worst=worst,random=null,save=null-raw,regret=raw-best,flat=flat,flat_gain=flat-raw,diff=diff,zero=zero,dx_gain=zero-diff,order=avg(matches)if matches else 0,informative=int(bool(matches)))
def compare(y,a,b):
    u,w=single(y,a),single(y,b)
    ll,x,hh=hybrid(y,a,b)
    lo,z,hi=hybrid(y,b,a)
    base=u['mae'];now=w['mae']
    d=base-now; v=(base-x+z-now)/2
    t=avg(b)-avg(a);j=mae(y,[r+t for r in a]);l=mae(y,[r-t for r in b])
    out={'old':base,'new':now,'gain':d,'hold_order':x,'hold_values':z,
        'order_at_old':base-z,'order_at_new':x-now,'p_lo':base-hi,'p_hi':base-lo,'q_lo':ll-now,'q_hi':hh-now,'order_lo':(base-hi+ll-now)/2,
        'order':d-v,'order_hi':(base-lo+hh-now)/2,'values':v,
        'min_route':min(base-hi,ll-now),'max_route':max(base-lo,hh-now),
        'mean_only':j,'spread_only':l,'level':(base-j+l-now)/2,'shape':(base-l+j-now)/2,
        'mass':u['best']-w['best'],'regret':u['regret']-w['regret'],
        'random':u['random']-w['random'],'save':w['save']-u['save'],
        'diff_gain':u['diff']-w['diff'],'flat_gain':w['flat_gain']-u['flat_gain']}
    for k,m in [('order','values'),('level','shape'),('random','save'),('mass','regret')]:
        assert abs(out[k]+out[m]-d)<1e-8
    return out
def aggregate(s,weights):
    return {k:fsum(w*d[k] for d,w in zip(s,weights))/sum(weights)for k in s[0]}
def out(name,rows):
    z=list(rows)
    assert all(list(r)==list(z[0])for r in z)
    write(name,' '.join(z[0].keys()),[r.values()for r in z])
def vec(r,k):return [float(x[k])for x in r]
if __name__=='__main__':
    single_rows=[];pair_rows=[];by=[]
    for sample,g in cases.items():
        if not g:continue
        for key in ['old','new','named','printed','late']:
            results=[single(vec(r,'target'),vec(r,key))for r in g.values()]
            for wt,h in [('papers',[1]*len(g)),('rows',list(map(len,g.values())))]:
                z=aggregate(results,h)
                if z['informative']<1:z['order']=''
                single_rows.append(dict(sample=sample,weight=wt,column=key,**z))
        for a,b in [('old','new'),('named','new'),('printed','named'),('late','new')]:
            scores=[]
            for k,r in g.items():
                y=vec(r,'target')
                q=compare(y,vec(r,a),vec(r,b));scores.append(q)
                if sample=='with_tags':
                    by.append(dict(group=k,n=len(r),before=a,after=b,**q))
            for wt,h in [('papers',[1]*len(g)),('rows',list(map(len,g.values())))]:
                z=aggregate(scores,h)
                z['min_route']=min(z['p_lo'],z['q_lo'])
                z['max_route']=max(z['p_hi'],z['q_hi'])
                pair_rows.append(dict(sample=sample,n=sum(map(len,g.values())),g=len(g),weight=wt,before=a,after=b,**z))
    out('singles',single_rows);out('comparisons',pair_rows);out('groups',by)
