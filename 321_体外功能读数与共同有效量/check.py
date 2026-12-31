from fractions import Fraction as F
from pathlib import Path
import csv,json
root=Path(__file__).resolve().parent
S=json.loads((root/'results.json').read_bytes())
def read(name):
    with (root/name).open(encoding='utf8') as f:return list(csv.DictReader(f))
def close(a,b):assert abs(float(a)-float(b))<1e-8
def boxes(w,v,wide=False):
    out={}
    for r in read('dual.csv'):
        i,j=int(r['table']),int(r['month'])
        if not j or (j==1 and v=='drop'):continue
        if v=='ep' and (i,j)==(22,1):r['H']='2.132'
        z=[]
        for k in ['R','H','content','sec_pct']:
            p=F(1,2000) if k in ('R','H') else F(1,20)
            x=F(r[k]);b=p
            if k!='sec_pct':b+=w*(F(r['pm_'+k])+(p if wide else 0))
            z.append((x-b,x+b))
        out[i,j]=z
    return out
def conflict(d,k):
    def val(a,m,t):return a[m][t]*a[2][t]**(k>=1)*a[3][t]**(k==2)
    return [(a,b) for a,x in d.items() for b,y in d.items() if val(x,0,1)<val(y,0,0) and val(x,1,0)>val(y,1,1)]
for v in ('us','ep','drop'):
    d=boxes(1,v)
    assert conflict(d,0)==[((22,9),(22,2))]
    for mode in [False,True]:
        z=boxes(1,v,mode)
        assert all(((22,9),(22,2)) in conflict(z,k) for k in range(3))
    crit=F(72,55);close(S[v]['order_k'],crit)
    order=[(21,2),(21,6),(21,3),(21,9),(22,3),(22,6),(22,9),(21,1),(22,1),(22,2),(21,12),(22,12)]
    if v=='ep':order.remove((22,1));order.append((22,1))
    for w,wide in [(crit,False),(F(144,111),True)]:
        assert conflict(boxes(w-F(1,10**7),v,wide),0)
        upper=boxes(w,v,wide)
        r=h=F(0)
        for a in order:
            if a not in upper:continue
            R,H=upper[a][:2];r=max(r,R[0]);h=max(h,H[0])
            assert r<=R[1] and h<=H[1],(v,a,float(r),float(h))
    for m in ('same','fixed','month','both'):
        for z in (-1,1):
            w=F(str(S[v]['K'][m]))+F(z,10**7)
            D=boxes(w,v);J=sorted(set(t for i,t in D))
            low={(i,j):H[0]/R[1] for (i,j),(R,H,*_) in D.items()}
            high={(i,j):H[1]/R[0] for (i,j),(R,H,*_) in D.items()}
            if m=='same':ok=max(low.values())<=min(high.values())
            if m=='fixed':ok=all(max(low[i,j] for j in J)<=min(high[i,j] for j in J) for i in (21,22))
            if m=='month':ok=all(max(low[i,j] for i in (21,22))<=min(high[i,j] for i in (21,22)) for j in J)
            if m=='both':ok=max(low[21,j]/high[22,j] for j in J)<=min(high[21,j]/low[22,j] for j in J)
            assert ok==(z>0)
print('Dual endpoints and two rounding rules passed')
for g in ('V','L','E'):
    data=[r for r in read('cap.csv') if r['block']==g and int(r['month'])>0]
    assert len(data)=={'V':12,'L':8,'E':20}[g]
    for m in (1,2):
        for k in ['P','CP','PM']:
            T={}
            for r in data:
                if k=='PM' and not r['sec_pct']:continue
                a=F(r['lower']);b=F(r['upper']);c=F(r['content']);u=F(1,20)
                e=(u if g=='E' else F(1,2))*(m-1)
                a-=e;b+=e
                if k=='CP':a*=c-u;b*=c+u
                if k=='PM':a*=100/(F(r['sec_pct'])+u);b*=100/(F(r['sec_pct'])-u)
                T[r['table'],int(r['month'])]=(a,b)
            f=S[g][str(m)][k]['both']['factor']
            for delta in [1e-7,-1e-7]:
                scale=F(str(f+delta))
                X={i:F(1) for i,j in T};Y={j:F(1) for i,j in T}
                for count in range(len(X)+len(Y)+1):
                    old=X.copy(),Y.copy()
                    for (i,j),(a,b) in T.items():
                        X[i]=min(X[i],Y[j]*b*scale)
                        Y[j]=min(Y[j],X[i]*scale/a)
                    if old==(X,Y):break
                assert (scale>=1 and old==(X,Y))==(delta>0),(g,k,m,delta)
            if k=='CP' and m==1:
                for j in Y:
                    l,h=S[g]['extra']['rounded']['monthly'][str(j)]
                    close(l,max(T[i,j][0] for i in X));close(h,min(T[i,j][1] for i in X))
assert F('12.05')*F('105.5')-F('13.05')*F('95.5')==25
print('All key comparisons passed')
