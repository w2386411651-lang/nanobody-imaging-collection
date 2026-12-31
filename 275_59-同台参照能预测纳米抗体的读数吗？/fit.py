"""Leave-instrument-out transfer tests on published log readouts."""
from kit import *
def slopes(p):
    return sorted({0.,1.}|{(b-d)/(a-c)for (a,b),(c,d)in combinations(p,2) if a!=c and 0<(b-d)/(a-c)<1})
def intercept(p,s):return median([y-s*x for x,y in p])
def lad(p):
    q=slopes(p)
    def loss(s):
        m=intercept(p,s)
        return sum(abs(y-s*x-m) for x,y in p)
    l,h=0,len(q)-1
    while l<h:
        k=(l+h)//2
        if loss(q[k])<=loss(q[k+1])+1.e-13:h=k
        else:l=k+1
    return q[l]
def ols(p):
    a,b=map(mean,zip(*p))
    den=sum((x-a)**2 for x,y in p)
    s=sum((x-a)*(y-b)for x,y in p)/den if den else 0.
    return s,b-a*s
def cv(d,group=False,full=True):
    pairs=point(d);keys=list(d);r=defaultdict(list)
    for i,(x,y) in zip(keys,pairs):
        train=[p for k,p in zip(keys,pairs)if (k[0]!=i[0] if group else k!=i)]
        b=[('base',0.),('transfer',1.)]
        if full:b+=[('half',.5),('LAD',lad(train))]
        fit=[(m,s,intercept(train,s))for m,s in b]
        if full:
            fit.append(('OLS',*ols(train)))
            if not group:fit.append(('within',0.,median([v for k,(u,v)in zip(keys,pairs)if k!=i and k[0]==i[0]])))
        for m,s,t in fit:
            v=t+s*x
            if m=='base':base=abs(v-y)
            r[m].append((i,len(train)if m!='within'else sum(k[0]==i[0] for k in keys)-1,s,t,v,y,abs(v-y),abs(v-y)-base))
    return r
def measures(row):
    a=[t[-2]for t in row];b=[t[-1]for t in row];n=len(a)
    return [n,f(mean(a)),f(exp(mean(a))),f(mean(b)),f(exp(mean(b))),sum(v< -1.e-12 for v in b),sum(abs(v)<=1.e-12 for v in b),sum(v>1.e-12 for v in b),f(med(a)),f(exp(med(a))),sum(v<=log(2.)for v in a),f(mean(t[2]for t in row))]
def delta(d):return mean(t[-1] for t in cv(d,False,False)['transfer'])
def fit():
    tab=[];rows=[];cuts=[];src=[]
    for j in 'ABCD':
        for mode in 'main labels ref4 resp10 restore all fig12 fig5'.split():
            if j in 'CD'and mode=='fig12':continue
            d=samples(j,mode)
            for i,v in d.items():src.append([j,mode,i,*map(f,v)])
            if mode in ['main','labels','fig12']:
                for i in d:
                    sub={k:v for k,v in d.items() if k!=i}
                    cuts.append([j,mode,i,*measures(cv(sub,False,False)['transfer'])])
            for group in [False,True] if mode=='main'else [False]:
                for m,row in cv(d,group,mode in ['main','labels','restore']).items():
                    g='group'if group else 'one'
                    tab.append([j,mode,g,'all',m,*measures(row)])
                    if mode=='main':
                        for a in 'NP':tab.append([j,mode,g,a,m,*measures([t for t in row if t[0].startswith(a)])])
                        for i,k,s,t,v,y,u,b in row:
                            rows.append([j,g,m,i,k,*map(f,[s,t,exp(v),exp(y),u,b])])
    hd=' n mae error_factor delta ratio wins tied losses median_log median_factor within2 mean_slope'
    write('data','series mode id X_um Y_nm pxX pxY',src)
    write('results','series mode split subgroup rule'+hd,tab)
    write('predictions','series split rule id n_train slope intercept estimate_nm figure_nm abs_log delta',rows)
    write('delete','series mode removed'+hd,cuts)
    for j in 'ABCD':
        for r in tab:
            if r[0]==j and r[1:4]==['main','one','all']:print(*r)
        a=[(float(r[6]),r[2])for r in cuts if r[:2]==[j,'main']];print('deletion',min(a),max(a))
if __name__=='__main__':fit()
