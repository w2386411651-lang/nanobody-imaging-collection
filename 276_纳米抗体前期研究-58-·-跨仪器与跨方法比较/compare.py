from bank import *
from decimal import Decimal
from itertools import product
def source(mode):
    data=defaultdict(lambda:defaultdict(dict))
    for z in read('source/direct'):
        if not z['value']:continue
        v=F(z['value'])
        h=F(10)**Decimal(z['value']).as_tuple().exponent/2 if mode=='round'else F(z['error'])*F(mode)
        data[z['study']][z['row']][z['col']]=(max(0,v-h),v+h)
    return data
def gm(x):return math.exp(mean(map(math.log,x)))
def loss(x,c):return max(x/c,c/x)
def best(x):return math.sqrt(min(x)*max(x))
def quantile(x,p):
    s=sorted(x);n=(len(s)-1)*p;f=n-int(n)
    return (1-f)*s[int(n)]+f*s[math.ceil(n)]
summ=[];tests=[];limits=[];deletes=[]
def report(src,t,pair):
    a,b=pair;w=sub(t,pair);n=len(w)
    key=list(w)
    r=[w[k][b][0]/w[k][a][0] for k in key]
    inv=sum((w[u][a][0]-w[v][a][0])*(w[u][b][0]-w[v][b][0])<0 for u,v in combinations(w,2))
    tied=sum((w[u][a][0]-w[v][a][0])*(w[u][b][0]-w[v][b][0])==0 for u,v in combinations(w,2))
    summ.append([src,pair,n,sum(z>1 for z in r),sum(z==1 for z in r),inv,tied,*map(fmt,[min(r),quantile(r,.05),quantile(r,.25),median(r),quantile(r,.75),quantile(r,.95),max(r),best(r),math.sqrt(max(r)/min(r)),mono(w,a,b)[0],mono(w,b,a)[0]]),key[r.index(min(r))],key[r.index(max(r))]])
    for k,center in [('none',lambda x:F(1)),('geo',gm),('log_median',lambda x:math.exp(median(map(math.log,x)))),('minimax',best)]:
        c=center(r)
        L=[loss(x,c)for x in r]
        held=[loss(z,center(r[:j]+r[j+1:]))for j,z in enumerate(r)]
        tests.append([src,pair,k,*map(fmt,[c,mean(L),max(L),gm(held),mean(held),max(held)]),sum(z<=2 for z in held)])
    for j,i in enumerate(key):
        y=r[:j]+r[j+1:]
        deletes.append([src,pair,i,fmt(math.sqrt(max(y)/min(y)))])
def lim(name,t,cols,mode):
    net=network(sub(t,cols));o=radius(net)
    limits.append([name,cols,mode,len(net),fmt(o[0]),o[3],*[len(maximum(net,F(q))[0])for q in ('5/4','3/2','2','3','5','10')]])
for grp in ('AB','CD','AC','BD','AD','BC'):
    for g in ('vector','raster'):
        report(g,tab(g),grp)
    lim('vector',tab(),grp,0)
report('plus_U',tab('vector',0,'AU'),'AU')
report('plus_V',tab('raster',0,'CV','partial'),'CV')
for p,col in [('B','SI'),('G','KE'),('E','KI'),('E','EI'),('E','KE'),('E','KEI')]:
    if len(col)==2:report(p,source(0)[p],col)
    for m in [0,'round',1,2]:lim(p,source(m)[p],col,m)
# Same nominal trial index is not interpreted as a biological pairing.
zs=read('source/tso')
def tso(f):
    return {k:{c:(f(q),f(q))for c in 'SI'if(q:=[F(v[c])for v in zs if v['row']==k])}for k in '123'}
for name,f in [('T',mean),('T_median',median),('T_geo',lambda q:F(str(gm(q))))]:
    report(name,tso(f),'SI')
    lim(name,tso(f),'SI',0)
qt=[]
trials=[[F(v['I'])/F(u['S']) for v in zs for u in zs if v['row']==u['row']==k]for k in '123']
for r in product(*trials):
    qt.append([*map(fmt,r),fmt(math.sqrt(max(r)/min(r))),int(max(r)<=4*min(r))])
write('tso_trials','x y z F two',qt)
write('pairs','sample columns n higher equal inversions ties low p05 p25 median p75 p95 high scale F monotone reverse low_id high_id',summ)
write('baselines','sample columns rule scale average worst loo_geo loo_avg loo_worst loo_2',tests)
write('sensitivity','sample columns width n F active at125 at15 at2 at3 at5 at10',limits)
write('deletions','sample columns excluded F',deletes)
print('Pairs',len(summ),'external trials',len(qt))
