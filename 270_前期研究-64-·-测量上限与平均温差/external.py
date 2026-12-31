"""Separate paper-level contrasts. NA remains an indicator in source data."""
from public import *
def load(name):
    return [(F(r['x']),F(r['dx']or '0'),F(r['y'])if r['y']else None,F(r['dy']or '0'))for r in read('source/external')if r['study']==name]
def diffs(t,cap=None):
    # restrict Y only for descriptive comparison
    return [(min(y,cap)if y is not None and cap is not None else y if y is not None else cap)-x
            for x,_,y,_ in t if y is not None or cap is not None]
def mean(v):return sum(v,F(0))/len(v)
def combine(t,cap=None):
    v=diffs(t,cap)
    b=[(dx,F('0.05'),dy if y!=None else 0,F('0.05')if y!=None else 0)for _,dx,y,dy in t if cap!=None or y!=None]
    r=mean([a[1]+a[3]for a in b]);q=mean([sum(a)for a in b])
    m=mean(v)
    leave=[mean(v[:i]+v[i+1:])for i in range(len(v))]if len(v)>1 else []
    return dict(n=len(v),delta=m,lo_round=m-r,hi_round=m+r,lo_pm=m-q,hi_pm=m+q,
            omit_min=min(leave,default=None),omit_max=max(leave,default=None))
out=[]
for label in ('N','W','Y'):
    z=load(label)
    known=[t for t in z if t[2]!=None]
    absent=[t for t in z if t[2]==None]
    out.append(dict(study=label,mode='numeric',omit_NA='',**combine(known)))
    if label=='N':out.append(dict(study=label,mode='top95',omit_NA='',**combine(z,95)))
    if label=='W':
        assert len(known)==1 and len(absent)==13
        for i in range(len(absent)):
            out.append(dict(study=label,mode='twelve',omit_NA=i+1,**combine(known+absent[:i]+absent[i+1:],95)))
save('external',out)
for label,mode in dict.fromkeys((r['study'],r['mode'])for r in out):
    g=[r for r in out if (r['study'],r['mode'])==(label,mode)]
    print(label,mode,[(k,round(float(fn(r[k]for r in g)),5))for k,fn in [('delta',min),('delta',max),('lo_pm',min),('hi_pm',max),('omit_min',min),('omit_max',max)]if g[0][k]!=None])
z=load('N')
h=2
observed=sum(v[2] for v in z if v[2]!=None)
critical=(sum(v[0]for v in z)-observed)/h
assert max(v[2]for v in z if v[2]!=None)<critical
print('critical',float(critical))
sweep=[]
for k in range(650,951):
    t=F(k,10)
    sweep.append(dict(window=t,mean_delta=mean(diffs(z,t)),sign=int(t>critical)-int(t<critical)))
save('windows',sweep)
