from bank import *
from statistics import correlation
from itertools import product
r=read('source/raster')
v=read('source/vector')
R={(z['id'],z['column']):F(z['value'])for z in r}
methods=[]
for x in read('source/published'):
    k=x['column']
    y=[float(z['value']) for z in r if z['column']==k]
    assert len(y)==int(x['n'])
    a,b,c=[float(x[j]) for j in ['mean','SD','SEM']]
    feasible=[n for n in range(1,41)if (b-.5)/math.sqrt(n)<=c+.5 and (b+.5)/math.sqrt(n)>=c-.5]
    methods.append([k,len(y),*map(fmt,[a,mean(y),b,pstdev(y),stdev(y),c,b/math.sqrt(len(y))]),'|'.join(map(str,feasible))])
write('summary_check','col n paper_mean graph_mean paper_SD graph_pop graph_sample paper_SEM conventional SEM_n',methods)
res=[]
for g in ['AU','AB','CA','DB']:
    pts=[t for t in v if t['pair']==g]
    z=[[float(t['value'])for t in pts if t['axis']==j]for j in 'xy']
    err=[abs(float(R[t['candidate_id'],t['column']])-float(t['value']))for t in pts]
    res.append([g,len(z[0]),fmt(correlation(*z)),fmt(max(err)),fmt(mean(err))])
write('overlap','columns n correlation max_abs_nM mean_abs_nM',res)
# These are examples of compatibility, not reconstructions of author's choices.
x={i:float(v)for (i,j),v in R.items()if j=='V'}
dot=[float(z['value'])for z in read('source/dots')]
print('Green dots',len(dot),mean(dot),pstdev(dot))
w=[]
for idx in combinations(x,6):
    z=[x[i]for i in idx];mu=mean(z)
    # A candidate mean must be in the indicated rounding window, even allowing 2 original pixels.
    if abs(mu-272)>.5+2/.375:
        w.append(['|'.join(idx),fmt(mu),fmt(pstdev(z)),fmt(stdev(z)),'mean_excluded_2px','-'])
        continue
    for label,sd in [('pop',pstdev),('sample',stdev)]:
        # Demonstrate one solution by centering/scaling to printed mu, SD.
        transformed=[272+(v-mu)*64/sd(z)for v in z]
        h=max(abs(a-b)for a,b in zip(z,transformed))
        # SD is 1-Lipschitz in sup norm for population SD, sqrt(n/(n-1)) for sample.
        if abs(sd(z)-64)>.5+2/.375*(math.sqrt(6/5)if label=='sample'else 1):flag='exclude_SD_2px'
        elif h<=1/.375:flag='witness_1px'
        elif h<=2/.375:flag='witness_2px'
        else:flag='unresolved'
        w.append(['|'.join(idx),fmt(mu),fmt(pstdev(z)),fmt(stdev(z)),label+'_'+flag,fmt(h)])
        if flag.startswith('witness'):
            assert round(sd(transformed)/math.sqrt(6))==26 and round(sd(transformed)/mean(transformed),3)==.235
write('subsets','six_ids mean popSD sampleSD check shift',w)
# Use shortened visible bars as an exploratory scenario. They are not a simultaneous confidence set.
inner=defaultdict(dict)
for s in read('source/inner'):
    if s['id']!='N14':inner[s['id']][s['column']]=(F(s['lo']),F(s['hi']))
G=network(inner)
chosen,c=maximum(G,F(2));w=[]
for k in sorted(chosen):
    t=max(c[j]*v[0]for j,v in inner[k].items())
    point={j:max(l,t/(2*c[j]))for j,(l,h) in inner[k].items()}
    assert all(inner[k][j][0]<=v<=inner[k][j][1]for j,v in point.items())
    assert max(c[j]*v for j,v in point.items())<=2*min(c[j]*v for j,v in point.items())
    for j,v in point.items():w.append([k,j,c[j],v,fmt(c[j]*v)])
write('within_bars','id column factor value corrected',w)
print('Visible bars scenario covers',len(chosen))
