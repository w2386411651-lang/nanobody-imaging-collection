"""Mass-balance countermodels for reported concentrations. Use proportions from 0 to 1."""
from decimal import Decimal
from fractions import Fraction as F
from math import sqrt
from itertools import combinations

def band(s):
    v=Decimal(s)
    d=F(10)**v.as_tuple().exponent/2
    return (F(v)-d,F(v)+d)

def percent(s,clip=False):
    lo,hi=band(s)
    return lo/100,min(1,hi/100) if clip else hi/100

def common(bands):
    low=max(l for l,h in bands)
    high=min(h for l,h in bands)
    g=max(1,low/high)
    return dict(low=low,high=high,ratio=g,one=(g-1)/(g+1),both=(sqrt(g)-1)/(sqrt(g)+1))

def concentration(c,a,f):
    l,h=band(c)
    L,H=band(a)
    m,n=percent(f)
    u,v=max(L/h,m),min(H/l,n)
    assert u<=v
    return dict(value=F(a)/F(c),display=F(f)/100,rounded_conc=[L/h,H/l],joint=[u,v],
           error_to_unit=[max(0,1-1/u),max(0,(u-1)/(u+1))])

def bounds(a,x):
    # Possible fraction both active and NOT classified in the oxidized category.
    return max(0,a-x),min(a,1-x)

def structure(row,ratio):
    x=F(row[4])/100
    xl,xh=percent(row[4],True)
    l,h=ratio['joint']
    scenarios={}
    for d in map(F,('0','.05','.15','.30')):
        g=(1-d)/(1+d)
        # Delta applies to center readings, not a confidence interval.
        scenarios[str(int(d*100))]=[max(0,l*(1-d)-xh),max(0,l*g-xh)]
    out=dict(x=x,central=bounds(ratio['value'],x),rounded=[max(0,l-xh),min(1-xl,h)],stress=scenarios,
             ratio_needed=l/xh,axis_shift=max(0,(l-xh)/2))
    if l>xh:out['relative_response_cap']=xh*(1-l)/((1-xh)*l)
    return out

def two_forms(xs,ys):
    # Error |beta*(1-x)+alpha*x-y| <= d. Input means only.
    # Convexity gives y2-d <= (1-t)*(y1+d)+t*min(1,y3+d).
    x,y,z=xs
    a,b,c=ys
    t=(y-x)/(z-x)
    d0=(b-(1-t)*a-t*c)/2
    d1=(b-(1-t)*a-t)/(2-t)
    d=max(0,d0,d1)
    slope=(min(1,c+d)-(a+d))/(z-x)
    beta=a+d-slope*x
    alpha=beta+slope
    est=[beta+slope*u for u in xs]
    assert 0<=alpha<=1 and 0<=beta<=1 and max(abs(e-v) for e,v in zip(est,ys))==d
    return dict(t=t,gap=2*d0,minimum=d,alpha=alpha,beta=beta,fit=est)

def audit(data):
    h,r=data['H'],data['R']
    rows=[]
    for line in h:
        s,c,a,f,o,v,idx=line
        z=concentration(c,a,f)
        sf=F(s)/100
        sl,sh=percent(s,True)
        L,H=band(v)
        l,u=z['joint']
        z.update(soluble=sf,parts=[1-sf,sf*(1-z['value']),sf*z['value']],
          relative_range=[sl*l,sh*u],panel=idx,nominal=F(v)/z['value'],
          nominal_range=[L/u,H/l],state=structure(line,z))
        rows.append(z)
    rb=[z['joint'] for z in rows]
    nb=[z['nominal_range'] for z in rows]
    return dict(rows=rows,combined=common(rb),
        conc_only=common([z['rounded_conc'] for z in rows]),
        leave_out=[common(rb[:i]+rb[i+1:]) for i in range(len(rb))],
        nominal_common=common(nb),needed_nominal_offset=max(max(0,l-1,1-u) for l,u in nb),
        form_test=two_forms([x['state']['x'] for x in rows],[x['value'] for x in rows]),
        comparisons=[concentration(*z) for z in r])
