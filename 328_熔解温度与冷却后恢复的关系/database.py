"""Aggregate-only sensitivity analysis. No sample identifiers, selections or sample estimates are exported."""
import math,json,csv,io
from itertools import combinations,groupby
from statistics import mean,median
from collections import Counter
from pathlib import Path
from read_public import primary
def dev(a): 
    m=mean(a)
    return [x-m for x in a]
def dot(a,b):return math.fsum(u*v for u,v in zip(a,b))
def ss(a,b):return dot(dev(a),dev(b))
def rank(a):
    counts=Counter(a)
    p=1
    d={}
    for k,n in sorted(counts.items()):
        d[k]=p+(n-1)/2;p+=n
    return [d[t] for t in a]
def r(x,y):
    return ss(x,y)/math.sqrt(ss(x,x)*ss(y,y))
def assoc(pairs):
    x,y=zip(*pairs)
    return dict(pearson=r(x,y),spearman=r(rank(x),rank(y)))
def counts(v):
    p=[0,0,0]
    for (x,y),(a,b) in combinations(v,2):
        h=(x-a)*(y-b)
        p[0 if h>0 else 1 if h<0 else 2]+=1
    return p
def within(groups):
    vx=[];vy=[];tt=[0,0,0];local=[]
    for g in groups:
        x,y=zip(*g)
        vx.extend(dev(x));vy.extend(dev(y))
        u=counts(g)
        tt=[a+b for a,b in zip(tt,u)]
        if sum(u[:2]):local.append((u[0]-u[1])/sum(u[:2]))
    return dict(centered=dot(vx,vy)/math.sqrt(dot(vx,vx)*dot(vy,vy)),pairs=tt,
        equal_mean_direction=mean(local),eligible=len(local),
        source_direction_counts=[sum(x>0 for x in local),sum(x<0 for x in local),sum(x==0 for x in local)])
def completion(x,y,m,exact,ranks):
    # Equal frequency multiset for missing outcomes, preserving only the one-dimensional marginal.
    n=len(y);k=len(m)
    if exact:
        # Each original unit split into n equal parts.
        ax=list(x)*n;ay=list(y)*n;bx=list(m)*n;by=list(y)*k
        assert Counter(by)==Counter({e:w*k for e,w in Counter(y).items()})
    else:
        ax=list(x);ay=list(y);bx=list(m)
        sy=sorted(y)
        # Generalized inverse CDF, ties at exact jumps assigned to the lower observation.
        by=[sy[((2*j+1)*n-1)//(2*k)] for j in range(k)]
    a=ax+bx;b=ay+by
    if ranks:a=rank(a);b=rank(b)
    cut=len(ax)
    ax,ay=a[:cut],b[:cut]
    bx,by=sorted(a[cut:]),sorted(b[cut:])
    va=ss(a,a);vb=ss(b,b);den=math.sqrt(va*vb)
    missing_norm=math.sqrt(ss(bx,bx)*ss(by,by))
    baseline=ss(ax+bx,ay+by)-ss(bx,by)
    lo=ss(bx,by[::-1]);hi=ss(bx,by)
    assert abs(baseline-(ss(ax,ay)+len(ax)*len(bx)/len(a)*(mean(ax)-mean(bx))*(mean(ay)-mean(by))))/den<1.e-10
    return dict(full_range=[(baseline+z)/den for z in (lo,hi)],
        zero_missing=baseline/den,required_missing=-baseline/missing_norm,
        missing_range=[lo/missing_norm,hi/missing_norm],blend=-(lo+baseline)/(hi-lo))
def restricted(s,x,y,ranked=False):
    # Each missing item can carry a distribution. Its average over missing items is fixed.
    mis=[(k,v) for k,_,v,b in s if b is None]
    n=len(y);m=len(mis)
    x=list(x);y=list(y);temp=x+[t for k,t in mis]
    if ranked:temp=rank(temp);y=rank(y)
    y=dev(y)
    den=math.sqrt(ss(temp,temp)*dot(y,y)*(n+m)/n)
    base=dot(temp[:n],y)
    groups={}
    for (k,_),a in zip(mis,temp[n:]):groups.setdefault(k,[]).append(a)
    inside=[0.,0.];averages=[]
    for g in groups.values():
        # Coupling between this source's empirical temperature and the common Y marginal.
        sx=sorted(g*n);sy=sorted(y*len(g))
        inside[0]+=dot(sx,sy[::-1])/n
        inside[1]+=dot(sx,sy)/n
        averages.extend([mean(g)]*len(g))
    a=sorted(averages*n);b=sorted(y*m)
    between=[dot(a,b[::-1])/n,dot(a,b)/n]
    return dict(within_only=[(base+v)/den for v in inside],between_only=[(base+v)/den for v in between])
def analysis(s):
    p=[(g,x,y) for g,_,x,y in s if y is not None]
    x,y=zip(*[(b,c) for a,b,c in p])
    m=[b for a,_,b,c in s if c is None]
    groups=[];summary=[[0,0,0] for _ in range(3)]
    for z in sorted(set(t[0] for t in s)):
        h=[(b,c) for a,b,c in p if a==z]
        l=sum(a==z for a,_,b,c in s)
        t=summary[0 if l==len(h) else 1 if h else 2]
        t[0]+=1;t[1]+=l;t[2]+=len(h)
        if h:groups.append(h)
    pairs=list(zip(x,y))
    loo=[]
    for i in range(len(groups)):
        rest=groups[:i]+groups[i+1:]
        loo.append({**assoc([t for o in rest for t in o]),"centered":within(rest)['centered']})
    n=len(s);k=len(m);a=mean(list(x)+m)
    h=math.fsum((v-a)*w for v,w in pairs)
    raw=[(h+100*math.fsum(min(0,v-a) if j==0 else max(0,v-a) for v in m))/n for j in [0,1]]
    ci={('fractional' if u else 'integer')+'_'+('spearman' if v else 'pearson'):completion(x,y,m,u,v)
         for u in [True,False] for v in [True,False]}
    return dict(n=n,valid=len(y),missing=k,coverage=len(y)/n,source_table=summary,
        n_source=len(set(t[0] for t in s)),paired_source=len(groups),known=assoc(pairs),all_pairs=counts(pairs),
        within=within(groups),leave_one={t:[min(v[t] for v in loo),max(v[t] for v in loo)] for t in loo[0]},
        tm_mean=[mean(x),mean(m)],tm_median=[median(x),median(m)],
        unknown_cov=raw,completion=ci,restricted={k:restricted(s,x,y,k=='spearman') for k in ('pearson','spearman')})
def cohorts(rows):
    a=[t for t in rows if t[2] is not None]
    return dict(database=a,camelids=[t for t in a if t[1] in ('Camel','Llama','Alpaca')],
         llama=[t for t in a if t[1]=='Llama'])
def main():
    rows,meta=primary()
    z={k:analysis(s) for k,s in cohorts(rows).items()}
    Path('sensitivity.json').write_bytes((json.dumps(z,indent=2)+'\n').encode())
    raw=io.StringIO(newline='')
    out=csv.writer(raw,lineterminator='\n')
    out.writerow(['group','method','CD','paired','observed_r','lower','if_missing_uncorrelated','upper','missing_r_at_zero','missing_r_min','missing_r_max'])
    for k,v in z.items():
        for method,case in v['completion'].items():
            out.writerow([k,method,v['n'],v['valid'],v['known'][method.split('_')[-1]],case['full_range'][0],case['zero_missing'],case['full_range'][1],case['required_missing'],*case['missing_range']])
    Path('bounds.csv').write_bytes(raw.getvalue().encode())
    for k,v in z.items():
        print(k,v['n'],v['valid'],v['source_table'],v['known'],v['within'])
        for name,t in v['completion'].items():print(name,[round(x,5) for x in [*t['full_range'],t['zero_missing'],t['required_missing']]])
if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    main()
