"""Standalone algebra and arithmetic verification, no third party packages or Internet."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from math import isclose,sqrt
import csv,json
from decimal import Decimal
import twopeaks as pk
import fractions_audit as cf

if not __debug__:raise SystemExit('Enable assertions.')
obs=json.loads(Path('observed.json').read_bytes())
v=json.loads(Path('results.json').read_bytes())
assert v==json.loads(json.dumps(dict(areas=pk.audit(obs),activity=cf.audit(obs)),default=float))
a=v['areas']
c=v['activity']
def eq(x,y):assert isclose(float(x),float(y),rel_tol=1e-10,abs_tol=1e-12),(x,y)
def stats(rows):
    eq(sum(w for w,_,_ in rows),1)
    assert all(0<=w<=1 and x>=0 and y>=0 and 0<x+y<=100 for w,x,y in rows)
    series=[[(w,f(b,u)) for w,b,u in rows] for f in
            (lambda b,u:b,lambda b,u:u,lambda b,u:100*b/(b+u),lambda b,u:100*u/(b+u))]
    def moments(z):
        m=sum(w*x for w,x in z)
        return m,sqrt(sum(w*(x-m)**2 for w,x in z))
    return [moments(z) for z in series]
for key,target in [('sd_example',[87.33,3.72,4.14,1.06]),('rounded_sd_example',[87.335,3.715,4.145,1.065])]:
    b,u,sb,su=target
    (x,y),(z,t),(p,sp),_=stats(a[key])
    for i,j in zip([x,z,y,t],target):eq(i,j)
    eq(p,a['max_bound_sd' if key=='sd_example' else 'rounded_max_bound_sd'])
    eq(p,100*(1-u/(b+u+(sb+su)*su/u)))
    assert p<96
for k in range(101):
    b,u=F('87.33'),F('3.72')
    p=b+(100-u-b)*k/100
    m=stats(pk.witness_means(b,u,p))
    eq(m[0][0],b);eq(m[1][0],u);eq(m[2][0],p)
swap=a['swap']
def recombine(w):
    return stats([[w,swap['b'][0],swap['u'][0]],[1-w,swap['b'][1],swap['u'][1]]])
s0,s1=map(recombine,swap['first_weights'])
for p,q,name in zip(s0[:2]+s1[2:],swap['summaries'],('total_bound','total_free','two_bound','two_free')):
    assert [f'{x:.2f}' for x in p]==obs['peak'][name]
    for x,y in zip(p,q):eq(x,y)
assert s0[3][0]>=s0[1][0] and s1[3][0]>=s1[1][0]
eq(3.715-2.455,a['gap_after_rounding'])
assert a['totals']['Tab1']==[100,103.1,100,100,100] and a['totals']['Tab2']==[100]*5
assert a['relaxed_sd_round'][1]<a['rounded_max_bound_sd']<a['mean_rounded'][1]<97.545
# Enumerate grids including zero single peaks, nonzero sums and unequal weights.
pts=[(b,u) for b,u in product(range(0,101,20),repeat=2) if 0<b+u<=100]
n=0
for sample in combinations_with_replacement(pts,3):
    for weights in [(1/3,1/3,1/3),(.1,.2,.7)]:
        (b,sb),(u,su),(p,sp),(q,sq)=stats([[w,*t] for w,t in zip(weights,sample)])
        if not b or not u:continue
        assert b-1e-9<=p<=100-u+1e-9
        assert p<=pk.upper(b,u,sb,su)+1e-9
        l,h=pk.extremal_bound(b,u,sb,su,sq)
        assert l-1e-9<=p<=h+1e-9
        n+=1
print('PASS',n,'grid cases, 101 sharp interval witnesses, two SD witnesses and changed weights.')
def span(s):
    d=Decimal(s)
    half=Decimal(5).scaleb(d.as_tuple().exponent-1)
    return [float(d-half),float(d+half)]
with open('ratios.csv',encoding='utf8') as f:ledger=list(csv.DictReader(f))
assert len(ledger)==7
for i,(row,z) in enumerate(zip(obs['H']+obs['R'],c['rows']+c['comparisons'])):
    t,r,f=row[1:4] if i<3 else row
    eq(z['value'],float(r)/float(t))
    assert abs(float(ledger[i]['computed_pct'])-100*z['value'])<1e-8
    v=[x/y for x,y in product(span(r),span(t))]
    l,h=max(min(v),span(f)[0]/100),min(max(v),span(f)[1]/100)
    eq(l,z['joint'][0]);eq(h,z['joint'][1]);assert l<=h
    if i<3:
        eq(sum(z['parts']),1)
        eq(z['parts'][2],float(row[0])*float(r)/float(t)/100)
        eq(z['nominal']*z['value'],float(row[5]))
        xl,xh=[x/100 for x in span(row[4])]
        lower,upper=z['state']['rounded']
        eq(lower,max(0,l-xh));eq(upper,min(h,1-xl))
        for key,(a1,b1) in z['state']['stress'].items():
            d=float(key)/100
            eq(a1,max(0,l*(1-d)-xh));eq(b1,max(0,l*(1-d)/(1+d)-xh))
assert c['comparisons'][0]['rounded_conc'][0]>1.53
assert c['rows'][1]['nominal_range'][1]<1<c['rows'][2]['nominal_range'][0]
# Feasible and infeasible sides of the calibration thresholds.
for omit,summary in enumerate(c['leave_out']+[c['combined']]):
    ratios=[x['joint'] for i,x in enumerate(c['rows']) if i!=omit]
    for name,count in [('one',1),('both',2)]:
        d=summary[name]
        for eps in [-1e-7,1e-7]:
            lo=max(l*(1-d-eps)/(1+d+eps)**(count-1) for l,h in ratios)
            hi=min(h*(1+d+eps)/(1-d-eps)**(count-1) for l,h in ratios)
            assert (lo<=hi)==(eps>0)
# Compare the optimization of the two-state model with every vertex in (alpha,beta,error).
def det(s):
    (a,b,c),(d,e,f),(g,h,i)=s
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
def minimize():
    from itertools import combinations
    constraints=[[1,0,0,1],[0,1,0,1],[-1,0,0,0],[0,-1,0,0],[0,0,-1,0]]
    for row in obs['H']:
        x=F(row[4])/100;y=F(row[2])/F(row[1])
        for sign in [-1,1]:constraints.append([sign*x,sign*(1-x),-1,sign*y])
    for sub in combinations(constraints,3):
        D=det([row[:3] for row in sub])
        if not D:continue
        pt=[F(det([[row[3] if i==j else row[i] for i in range(3)] for row in sub]),D) for j in range(3)]
        if all(sum(v*w for v,w in zip(row,pt))<=row[3] for row in constraints):yield pt[2]
eq(min(minimize()),c['form_test']['minimum'])
print('PASS all seven concentration rows, denominator intervals, calibration windows and LP vertices.')
