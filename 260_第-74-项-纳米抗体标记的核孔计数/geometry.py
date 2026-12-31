"""Descriptive spacing sensitivity in the coordinate reanalysis. No classifier is learned."""
from analysis import *
from subsets import getpairs
from pairs import mass
from math import dist
def main():
    pairs=getpairs()
    B,ids,dup,data=source()
    P={(a,b):phase([u for _,u in data[a,12,b]])for a,b in product(algs,rings)}
    by=defaultdict(list);details=[];bins=[];summary=[];denom=defaultdict(int)
    for r in read('source/xyz'):
        a=r['method'];i=int(r['pore']);xyz=tuple(float(r[k])for k in 'xyz')
        b=rings[xyz[2]>0];u=round((degrees(atan2(xyz[1],xyz[0]))%360)*1e6)%360000000
        t=sector(u,P[a,b])+(8 if b=='NR'else 0)
        by[a,i,t].append(xyz)
    for i,j,x,y in pairs:
        k=min(sum(x),sum(y));equal=sum(x)==sum(y)
        for mode in ['raw','same']+(['equal'] if equal else []):denom[mode]+=1
        for a,id,T in zip(algs,(i,j),(x,y)):
            for t,s in enumerate(T):
                assert len(by[a,id,t])==s
                if s<2:continue
                wt=mass(sum(T),k,s)/comb(s,2)
                for u,v in combinations(by[a,id,t],2):
                    details.append((a,i,j,t,s,int(s==2),wt,int(equal and s==2),dist(u,v),dist(u[:2],v[:2])))
    for idx,mode in enumerate(['raw','same','equal'],5):
        for f,label in [(8,'xyz'),(9,'xy')]:
            v={a:sorted([(abs(r[f]-10.9),r[idx]) for r in details if r[0]==a and r[idx]>0])for a in algs}
            totals=[fsum(w for x,w in v[a])for a in algs]
            n=denom[mode]*16
            for h in [1,2,3,5,8,10000]:
                vals=[fsum(w for x,w in v[a]if x<=h)for a in algs]
                summary.append([mode,label,h if h<10000 else 'all',denom[mode],*totals,*vals,*[100*z/n for z in vals],100*(vals[1]-vals[0])/n,*[100*z/t for z,t in zip(vals,totals)]])
            allD=defaultdict(lambda:[0,0])
            for k,a in enumerate(algs):
                for d,w in v[a]:allD[d][k]+=w
            x=y=0;out=[]
            for d,(u,w)in sorted(allD.items()):
                x+=u;y+=w
                out.append((d,100*x/n,100*y/n,100*(y-x)/n,100*(y/totals[1]-x/totals[0])))
            for key,r in [('min',min(out,key=lambda t:t[3])),('max',max(out,key=lambda t:t[3])),('frac_min',min(out,key=lambda t:t[4])),('frac_max',max(out,key=lambda t:t[4]))]:
                bins.append((mode,label,key,*r))
    write('spacing','sample plane width pores total_A total_B in_A in_B pct_A pct_B pp share_A share_B',summary)
    write('spacing_extrema','sample plane stat width pct_A pct_B pp share_change',bins)
    write('lengths','method GA G5M segment occupancy raw same equal xyz xy',details)
if __name__=='__main__':main()
