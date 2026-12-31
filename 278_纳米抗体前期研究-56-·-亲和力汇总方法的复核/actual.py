"""Read only anonymous workbook caches. Do not interpret display precision as independent measurements."""
from base import *
from math import prod
from statistics import geometric_mean,stdev,mean,pstdev
from math import log,exp,sqrt
def span(x,d=F(1,2)):
    a,b=parse(x);return a-d*b,a+d*b
def unit(q,k):
    assert q>0
    return F(10)**(Decimal(str(float(q))).adjusted()-k+1)
def decimal_box(x,pad):
    v=F(x);e=unit(v,3)*pad
    return v-e,v+e
def var(s):
    m=sum(s)/len(s)
    return sum((x-m)**2 for x in s)/(len(s)-1)
def exact(s,m,d):
    l,h=span(m);a,b=span(d);n=len(s)
    return (l**n<=prod(s)<=h**n, a*a<=var(s)<=b*b)
def bounds(B,m,d):
    n=len(B)
    l,h=span(m);a,b=span(d)
    gl=prod(x for x,y in B);gh=prod(y for x,y in B)
    g=gl<=h**n and gh>=l**n
    # Exact minimum variance by solving mean(clip(t,lo_i,hi_i))=t.
    # Maximum at a box vertex (variance is convex).
    ends=sorted({e for z in B for e in z})
    def vmin():
        for x,y in zip(ends,ends[1:]):
            t=(x+y)/2
            J=[max(u,min(v,t))for u,v in B if t<u or t>v]
            if not J:return F(0)
            t=sum(J)/len(J)
            if x<=t<=y:return var([max(u,min(v,t)) for u,v in B])
        return var([u for u,v in B])
    s=vmin()<=b*b and max(var(v)for v in product(*B))>=a*a
    return g,s
def fmt(q):return format(float(q),'.12g')
def audit():
    tests=[];summary=[];options=[];comp=[];per=[];conds=[]
    for table in inp('source/table'):
        p=table['panel'];rows=[r for r in inp('source/visible')if r['panel']==p]
        n=int(table['n']);assert n==len(rows)
        for r in rows:
            x,y,z=[F(r[k])for k in 'XYZ']
            s=(y/x)/z-1
            b0=[decimal_box(r[k],F(1,2))for k in 'XYZ']
            (a,A),(b,B),(c,C)=b0
            per.append((p,r['sheet_row'],fmt(s*100),int(c*a<=B and C*A>=b)))
        for k,e in zip('XYZ','uvw'):
            f=[F(r[k])for r in rows]
            gm=geometric_mean(f);sd=stdev(f)
            flags=exact(f,table[k],table[e]);assert all(flags)
            summary.append([p,k,len(f),fmt(gm),table[k],fmt(sd),table[e],fmt(mean(f)),*map(int,flags)])
        z=[F(r['Z']) for r in rows]
        x=[F(r['X']) for r in rows];y=[F(r['Y']) for r in rows]
        q=[j/i for j,i in zip(y,x)]
        for ss,nm in [(z,'stored'),(q,'recomputed')]:
            g=geometric_mean(ss);sd=stdev(ss);ls=stdev(map(lambda a:log(float(a)),ss))
            mo=[mean([v for r,v in zip(rows,ss)if r['stratum']==j])for j in sorted(set(r['stratum']for r in rows))]
            gg=[geometric_mean([v for r,v in zip(rows,ss)if r['stratum']==j])for j in sorted(set(r['stratum']for r in rows))]
            options.append([p,nm,*[fmt(a*1e9)for a in [g,mean(ss),sum(y)/sum(x),sd,sd/sqrt(n),pstdev(ss),g*(exp(ls)-1),mean(mo),geometric_mean(gg)]]])
            for group in sorted(set(r['stratum']for r in rows)):
                take=lambda col:[v for r,v in zip(rows,col) if r['stratum']==group]
                conds.append([p,nm,group,len(take(ss)),fmt(geometric_mean(take(ss))*1e9),fmt(mean(take(ss))*10**9),fmt(sum(take(y))/sum(take(x))*10**9)])
        for size in range(2,n+1):
            for s in combinations(rows,size):
                for w in (F(0),F(1,2),F(1)):
                    f=[decimal_box(r['Z'],w)for r in s]
                    targ=table['display_z'],table['display_w']
                    center,disp=bounds(f,*targ)
                    target_flags=[flag for k,e in zip('XYZ','uvw')for flag in bounds([decimal_box(r[k],w)for r in s],table[k],table[e])]
                    tests.append([p,' '.join(r['sheet_row']for r in s),size,str(w),int(center),int(disp),int(center and disp),sum(target_flags),int(all(target_flags))])
        lo,hi=span(table['Z']);i,j=span(table['display_z'])
        comp.append([p,n,table['figure_n'],table['display_z'],table['display_w'],*map(int,exact(z,table['display_z'],table['display_w'])),int(max(lo,i)<=min(hi,j))])
    for r in inp('source/control'):
        (a,A),(b,B),(c,C)=[span(r[k]) for k in 'XYZ']
        per.append(('control',r['run'],fmt((F(r['Y'])/F(r['X'])/F(r['Z'])-1)*100),int(c*a<=B and C*A>=b)))
    put('summaries','panel column n geometric table_center sample_sd table_sd arithmetic center_ok sd_ok',summary)
    put('figure','panel table_n caption_n printed_z printed_error gm_matches sd_matches rounding_overlap',comp)
    put('variants','panel source GM_nM AM_nM ratio_nM SD_nM SEM_nM population_nM GM_times_GSD_minus_one_nM stratum_AM_nM stratum_GM_nM',options)
    put('strata','panel source stratum n GM_nM AM_nM ratio_nM',conds)
    put('subsets','panel rows size padding center_possible sd_possible both_not_excluded table_hits table_not_excluded',tests)
    put('individual','panel row relative_percent within_precision',per)
    for p in ['E','H']:
        for w in ['0','1/2','1']:
            zz=[q for q in tests if q[0]==p and q[3]==w]
            print(p,w,len(zz),'not excluded (figure, table)',[[r[1] for r in zz if r[k]]for k in (6,8)])
    print('individual',Counter((m[0],m[3])for m in per), 'figure',comp)
    assert len(tests)==(57+26)*3
if __name__=='__main__':audit()
