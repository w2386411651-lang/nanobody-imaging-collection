"""After inspection: do differences cancel? Check all 3 measurement pairs, all feasible unlabeled experiment partitions."""
from analysis import *
def partitions(n,k,t=(0,)):
    if len(t)==n:
        if max(t)==k-1:yield t
    else:
        for x in range(min(k,2+max(t))):yield from partitions(n,k,t+(x,))
def delta(t,v,k):return sum(F(sum(x for x,y in zip(v,t)if y==i),t.count(i))for i in range(k))/k
def main():
    groups=[];ranges=[];deltas=[]
    for g in 'SU':
        for a,b in combinations(range(3),2):
            name='GEI'[a]+'GEI'[b];ids=[];v=[]
            for i,V in cells().items():
                if i[0]!=g or V[a][3]==None:continue
                old,new=[V[a][j]-V[b][j]for j in [3,4]]
                d=abs(new)-abs(old)
                v.append(d);ids.append(i);deltas.append([g,name,i,old,new,d])
            n=len(v)
            drops=[F(sum(v)-x,n-1)for x in v]
            ranges.append([g,name,n,sum(x>0 for x in v),v.count(0),sum(x<0 for x in v),avg(v),float(min(drops)),float(max(drops)),avg(v)-2,avg(v)+2,float(min(drops))-2])
            for k in ([1,2,3] if n==7 else [3]):
                z=[(delta(t,v,k),''.join(str(x+1)for x in t))for t in partitions(n,k)]
                lo,m=min(z);hi,h=max(z)
                groups.append([g,name,n,k,'/'.join(ids),len(z),float(lo),float(hi),float(lo)-2,float(hi)+2,m,h])
    write('pair_shifts','state pair cell signed_raw signed_adj change_abs',deltas)
    write('pair_robust','state pair n larger equal smaller mean_change drop_min drop_max rounding_lo_outer rounding_hi_outer drop_round_lo_outer',ranges)
    write('partitions','state pair n groups cells cases min max rounding_lo_outer rounding_hi_outer min_group max_group',groups)
if __name__=='__main__':main()
