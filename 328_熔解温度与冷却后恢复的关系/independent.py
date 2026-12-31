"""Independent checks. LP uses only aggregate margins and transported weights."""
from pathlib import Path
from itertools import product
from collections import Counter
import json
import numpy as np
from scipy.optimize import linprog
from scipy.stats import spearmanr,rankdata
from scipy.sparse import kron,vstack,eye,csr_matrix
if not __debug__:raise SystemExit('Assertions required')
count=0
def close(x,y,tol=2.e-8):assert np.allclose(x,y,atol=tol,rtol=tol),(x,y)
def transport(x,y):
    global count
    # Row-sum constraints preserve the supplied temperatures; column sums fix the recovery marginal.
    vals,N=np.unique(x,return_counts=True)
    response,M=np.unique(y,return_counts=True)
    n,m=len(N),len(M)
    constraints=vstack([kron(eye(n),np.ones((1,m))),kron(np.ones((1,n)),eye(m))],format='csr')
    # Each x has m_total units of mass; scale the objective back to one per observation.
    targets=np.r_[N*len(y),M*len(x)].astype(float)
    cost=np.outer(vals,response).reshape(-1)
    out=[]
    for sign in [1,-1]:
        z=linprog(sign*cost,A_eq=constraints,b_eq=targets,method='highs')
        assert z.success and min(z.x)>-1.e-7
        close(constraints@z.x,targets)
        assert np.max(constraints.T@z.eqlin.marginals-sign*cost)<1.e-7
        close(targets@z.eqlin.marginals,z.fun)
        out.append(sign*z.fun/len(y))
        count+=1
    return np.array(out)
def corr(x,y):return np.corrcoef(x,y)[0,1]
def check(raw,scope,r):
    a=[(p['Info']['Reference']['DOI'],p['Tm']['Circular dichroism']['value'],p['Tm']['Refolding (%)']['value']) for p in raw
       if p['Tm']['Circular dichroism']['value'] is not None and (not scope or p['Origin']['Source']['value'] in scope)]
    known=[(g,x,y) for g,x,y in a if y is not None]
    unknown=[(g,x) for g,x,y in a if y is None]
    g,x,y=zip(*known);g1,m=zip(*unknown)
    n=len(x);k=len(m)
    assert len(a)==r['n'] and n==r['valid'] and k==r['missing']
    close(corr(x,y),r['known']['pearson']);close(spearmanr(x,y).statistic,r['known']['spearman'])
    # Residualize by projection onto one indicator per publication.
    design=np.array([[t==l for t in sorted(set(g))] for l in g],float)
    resid=np.eye(n)-design@np.linalg.pinv(design)
    close(corr(resid@x,resid@y),r['within']['centered'])
    u=np.r_[x,m];u=u-u.mean()
    close([(u[:n]@y+100*u[n:][u[n:]*s>0].sum())/len(u) for s in (-1,1)],r['unknown_cov'])
    for key in ['pearson','spearman']:
        a1=np.r_[x,m].astype(float);a2=np.array(y,float)
        if key=='spearman':a1=rankdata(a1);a2=rankdata(a2)
        a1-=a1.mean();a2-=a2.mean()
        denominator=a1.std()*a2.std()*(n+k)
        obs=a1[:n]@a2
        t=a1[n:]
        pv=r['completion']['fractional_'+key]
        close(obs/denominator,pv['zero_missing'])
        close(-obs/(np.std(t)*np.std(a2)*k),pv['required_missing'])
        close((obs+transport(t,a2))/denominator,pv['full_range'])
        within=0
        between=np.empty_like(t)
        for tag in sorted(set(g1)):
            j=np.asarray(g1)==tag
            within=within+transport(t[j],a2)
            between[j]=np.mean(t[j])
        close((obs+within)/denominator,r['restricted'][key]['within_only'])
        close((obs+transport(between,a2))/denominator,r['restricted'][key]['between_only'])
        # Finite completion cross-check by matching one quantile to each rank.
        ys=np.quantile(y,(np.arange(k)+.5)/k,method='inverted_cdf')
        order=np.argsort(m,kind='stable')
        vals=[]
        for z in [ys[::-1],ys]:
            full=np.r_[y,z[np.argsort(order)]]
            w=np.r_[x,m]
            vals.append(corr(w,full) if key=='pearson' else spearmanr(w,full).statistic)
        close(vals,r['completion']['integer_'+key]['full_range'])
def controls():
    d=json.loads(Path('controls.json').read_bytes())
    a=np.asarray(d['cd'][:6],float)
    b=a[:,:,0]
    close(corr(*b.T),d['correlations'][2])
    e=np.eye(6)-np.ones((6,6))/6
    f=np.kron(np.eye(3),np.array([[.5,-.5],[-.5,.5]]))
    h=np.array(list(product([-1,1],repeat=11)),float)
    rnd=np.zeros((len(h),6,2))
    rnd[:,a[:,:,1]!=0]=h
    for k,v in d['corner_ranges'].items():
        z=b+float(k)*rnd*a[:,:,1]
        out=[]
        for p in [f,e-f,e]:
            s=np.einsum('ia,ab,ib->i',z[:,:,0],p,z[:,:,1])
            out.append([min(s),max(s)])
        close(out,v)
q=json.loads(Path('sensitivity.json').read_bytes())
raw=json.loads(Path('inputs/database.json').read_bytes())
for k,s in [('database',()),('llama',('Llama',)),('camelids',('Llama','Camel','Alpaca'))]:
    check(raw,s,q[k])
controls()
print('PASS',count,'transportation LP certificates, direct rank checks, least squares and 2048-corner matrix tests.')
