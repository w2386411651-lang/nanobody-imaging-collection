"""Optional check with the archived table. Only aggregate summaries are written."""
from rebuild import build,mom
from sizes import sizes,calc
from proof import *
import sys
def run(path):
    v,ref=build(path)
    assert all(paper(mom(v[k]))==q for k,q in D.items())
    R=calc()
    large,small=sizes()
    totals=[]
    by=defaultdict(list)
    for i,p in large.items():
        sub=without(large,i)
        x,y,b,*_=decomp(sub);s=b[1]/b[0]
        for n in (1,2):
            a=[]
            for t in combinations(v[i],n):
                u=paper(mom(t))
                a.append(((u.y-y)**2,(u.y-y-s*(u.x-x))**2))
            g,h=map(mean,zip(*a))
            assert [i,g,h,h-g] in R['draw'+str(n)]
            by[n].append([g,h,len(a)])
    for n,a in by.items():
        b,c,m=zip(*a)
        totals.append([n,sum(m),mean(b),mean(c),mean(c)-mean(b)])
    write('source/subsampling_check','size combinations MSE0 MSE1 delta',totals)
    values=[]
    for k,r in v.items():
        for i in range(len(r)):
            a=r[:i]+r[i+1:]
            z=D|{k:paper(mom(a))} if a else without(D,k)
            values.append((cor(decomp(z)[2]),metrics(z)[2]))
    assert len(values)==88
    a,b=zip(*values)
    write('source/row_check','count min_r max_r min_delta max_delta improve',[[len(b),min(a),max(a),min(b),max(b),sum(t<0 for t in b)]])
    print('Raw moment and subset checks passed.',len(values))
if __name__=='__main__':run(Path(sys.argv[1]))
