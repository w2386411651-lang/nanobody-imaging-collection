"""Analyses and sensitivity checks. Ratios are separate model checks, not probabilities."""
from bounds import *
from math import factorial,log
from itertools import combinations
import json,sys

def interval(A):
    return max(z[0] for z in A.values()),min(z[1] for z in A.values())
def month(A):
    return {j:interval(cut(A,t=[j])) for j in ids(A)[1]}
def sensitivity(A):
    I,J=ids(A)
    def view(a):
        return {m:verify(a,m)['factor'] for m in ('fixed','month','both')}
    out=dict(remove_time={j:view(cut(A,t=set(J)-{j})) for j in J},remove_row={i:view(cut(A,r=set(I)-{i})) for i in I})
    if 18 in J:out['last']=view(cut(A,t=[18,24]))
    return out
def exponent(C,P):
    # Solve all pairwise constraints in gamma >= 0 at once.
    lo=0;hi=1e99;lt=ht=None
    I,J=ids(C)
    for j in J:
        for a,b in permutations(I,2):
            X=C[a,j][0]/C[b,j][1];Y=P[b,j][1]/P[a,j][0]
            if X==1:
                if Y<1:return None
                continue
            g=log(float(Y))/log(float(X))
            if X>1 and g<hi:hi=g;ht=(a,b,j)
            if X<1 and g>lo:lo=g;lt=(a,b,j)
    if lo>hi:return None
    return [lo,hi,lt,ht]
def matchings(C,P):
    I,J=ids(C)
    possible=[]
    for j in J:
        per=[]
        for seq in permutations(I):
            lo,hi=interval({a:mul(C[b,j],P[a,j]) for a,b in zip(I,seq)})
            if lo<=hi:per.append(seq)
        possible.append(set(per))
    return dict(month=[len(s) for s in possible],assignments=prod(len(s) for s in possible),total=factorial(len(I))**len(J),
                uniform=len(set.intersection(*possible)),rows=factorial(len(I)))
def capextra(g):
    A=cap(g,0);B=cap(g,1)
    C,P=B['C'],B['P']
    def accept(w):
        bands={}
        for i,(l,h) in P.items():
            v=A['P'][i][0];bands[i]=mul(C[i],(v+w*(l-v),v+w*(h-v)))
        return all(l<=h for l,h in month(bands).values())
    out={'CIwidth':min_width(accept),'permutation':matchings(C,P)}
    for tag,c in [('printed',A['C']),('rounded',C)]:
        p={i:mul(c[i],P[i]) for i in c}
        out[tag]=dict(exponent=exponent(c,P),monthly=month(p),common=interval(p),month_factor=verify(p,'month')['factor'])
    out['Pmonth']=month(P)
    return out
def order(D,sub=None):
    # Pick a common increasing order, or record the cycle of forced precedences.
    R=D['R'];H=D['H'];n=set(sub if sub is not None else R)
    blocked={a:{b for b in n if H[b][1]<H[a][0] or R[b][1]<R[a][0]} for a in n}
    conflict=sorted((a,b) for a in n for b in n if R[a][1]<R[b][0] and H[b][1]<H[a][0])
    vals=[];h=r=F(0)
    while n:
        pool=[k for k in n if not (blocked[k]&n)]
        if not pool:return dict(feasible=False,conflict=conflict)
        a=min(pool);n.remove(a)
        h=max(h,H[a][0]);r=max(r,R[a][0])
        assert h<=H[a][1] and r<=R[a][1]
        vals.append([a,r,h])
    return dict(feasible=True,chosen=vals)
def monotone(D):
    K=D['R']
    return {k:order(D,[i for i in K if i[0]==k] if k!='all' else None) for k in ('21','22','all')}
def dualextra(v):
    a=dual(1,True,v)
    timings=ids(a['ratio'])[1]
    out={'fixed_bound':{},'K':{},'monotone':{},'leave':{},'widths':{}}
    for m in ('same','fixed','month','both'):
        out['K'][m]=min_width(lambda w:ok(dual(w,True,v)['ratio'],m))
    for i in ('21','22'):
        out['fixed_bound'][i]=min_width(lambda w:ok(cut(dual(w,True,v)['ratio'],[i]),'same'))
    out['monthly']=month(a['ratio'])
    for r in [False,True]:
        for w in [0,1,2]:
            d=dual(w,r,v)
            key=f'{w}_{int(r)}'
            out['monotone'][key]=monotone(d)
            out['widths'][key]={k:{m:verify(A,m) for m in ('same','fixed','month','both')} for k,A in d.items()}
    out['order_k']=min_width(lambda w:order(dual(w,True,v))['feasible'])
    out['leave']=sensitivity(a['ratio'])
    out['reverse']={w:dict(lo=div(dual(w,True,v)['ratio']['22',9],dual(w,True,v)['ratio']['22',2])[0]) for w in (0,1,2)}
    return out
def report():
    R={}
    for group in ('V','L','E'):
        G=R[group]={'extra':capextra(group)}
        for mode in [0,1,2]:
            d=cap(group,mode);out=G[mode]={}
            for k,A in d.items():
                out[k]={m:verify(A,m) for m in ('same','fixed','month','both')}
                out[k]['sensitivity']=sensitivity(A)
    for ver in ('us','ep','drop'):R[ver]=dualextra(ver)
    return R
def tidy(obj):
    if isinstance(obj,(float,F)):return round(float(obj),10)
    if isinstance(obj,dict):return {str(k):tidy(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)):return [tidy(v) for v in obj]
    return obj
if __name__=='__main__':
    S=tidy(report());dest=root/'results.json'
    if '--save' in sys.argv:dest.write_text(json.dumps(S,indent=1,allow_nan=False)+'\n',encoding='utf8')
    else:assert S==json.loads(dest.read_bytes())
    for g in ('V','L','E'):print(g,S[g]['extra']['permutation'],S[g]['extra']['rounded']['exponent'])
    for v in ('us','ep','drop'):print(v,S[v]['K'],S[v]['order_k'])
    print('PASS')
