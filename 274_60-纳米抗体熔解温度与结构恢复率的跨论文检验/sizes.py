"""Finite-population downsampling of published paper averages, with a common training set."""
from kit import *
def riskpair(p,train,k):
    x,y,b,*_=decomp(train);s=b[1]/b[0]
    w=F(p.n-k,k*(p.n-1))if k<p.n else F(0)
    vx=p.xx-p.x*p.x;vy=p.yy-p.y*p.y;c=p.xy-p.x*p.y
    base=(p.y-y)**2+w*vy
    fit=(p.y-y-s*(p.x-x))**2+w*(vy+s*s*vx-2*s*c)
    return base,fit
def sizes(z=D):
    large={i:t for i,t in z.items()if t.n>=3};small={i:t for i,t in z.items()if t.n<3}
    return large,small
def calc(z=D):
    large,small=sizes(z);t=defaultdict(list)
    for i,u in large.items():
        train=without(large,i)
        def record(k,v):
            a,b=map(mean,zip(*v))
            t[k].append([i,a,b,b-a])
        record('full',[riskpair(u,train,u.n)])
        for size in [1,2]:
            record('draw'+str(size),[riskpair(u,train,size)])
            record('actual'+str(size),[riskpair(q,train,size)for q in small.values()if q.n==size])
        record('mixed',[riskpair(u,train,q.n)for q in small.values()])
        record('actual',[riskpair(q,train,q.n)for q in small.values()])
    return t
def summary(t,k):
    a,b,r=map(mean,zip(*(p[1:]for p in t[k])))
    return a,b,r
def go():
    t=calc();large,small=sizes()
    rows=[];summary_table=[];smallrows=[]
    for m,v in t.items():
        rows.extend([m,*r]for r in v)
        a,b,h=summary(t,m);r=[s[-1]for s in v]
        summary_table.append([m,a,b,h,sqrt(a),sqrt(b),min(r),max(r),sum(p<0 for p in r)])
    for i in large:
        train=without(large,i)
        for j,p in small.items():
            a,b=riskpair(p,train,p.n)
            smallrows.append([i,j,p.n,a,b,b-a])
    write('matched','test held_train_id MSE0 MSE1 delta',rows)
    write('matched_summary','test MSE0 MSE1 delta RMSE0 RMSE1 min_delta max_delta folds_better',summary_table)
    write('small','left_from_training id n squared0 squared1 delta',smallrows)
    print(Path('matched_summary.csv').read_text())
    print('delta matched contrast',float(summary(t,'actual')[2]-summary(t,'mixed')[2]))
    print('individual mean small',[(k,float(mean(r[-1]for r in smallrows if r[1]==k)))for k in small])
    print('min/max shifts',[(i,f(u[-1]-v[-1]))for i,(u,v)in enumerate(zip(t['actual'],t['mixed']))])
    print('remove small',[(i,float(summary(calc(without(D,i)),'actual')[2]))for i in small])
if __name__=='__main__':go()
