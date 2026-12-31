"""Conditional bookkeeping, not estimates of antibody activity."""
import re
import xml.etree.ElementTree as ET
from math import sqrt
from itertools import product

def text(e):return ' '.join(''.join(e.itertext()).split())
def read(path):
    doc=ET.parse(path)
    def sec(k):return text(doc.find(".//sec[@id='S%s']"%k))
    # Extract only the published aggregate measurements.
    groups=list(map(float,re.findall(r'(\d+\.\d+) μM',sec(19))))
    assert groups==[9.35,7.02,12.66,14.93]
    xr=text(doc.find(".//fig[@id='F2']/caption"))
    uv=[list(map(float,p)) for p in re.findall(r'(\d+\.\d+) ± (\d+\.\d+) %',xr)]
    assert len(uv)==4
    init=sec(10).split('mixtures of ')[-1]
    c=list(map(float,re.findall(r'(\d+(?:\.\d+)?) nM',init)))
    assert len(c)==15 and c[0]==100
    tab=[[text(k) for k in row] for row in doc.find('.//table-wrap').findall('.//tr')]
    masses=[list(map(float,row[1:])) for row in tab if row[0]=='Sequence (kDa)'][0]
    assert masses==[26.9,15.2,42.1]
    assert tab[13][2].startswith('1.72') and tab[13][3].startswith('3.35')
    assert '34.26 ± 1.67' in text(doc.find('.//body'))
    return dict(g=[groups[0],groups[1]],n=groups[2:],uv=uv,total_g=c[0],x=c[1:],
                mass=masses,apparent=34.26,apparent_pm=1.67)

def ratio_range(g,n):
    return [(g-.005)/(n+.005),(g+.005)/(n-.005)]

def response(l,p):
    return (1-l)/l*(1-p)/p

def converted(l,gain):
    return (1-l)/(1-l+gain*l)

def sensitivity(lrange,prange):
    l,h=lrange;low,high=prange
    return dict(gap=1-high-h,required=[response(h,high),response(l,low)])

def mixture(obs,i,values):
    g,n=obs['g'][i],obs['n'][i]
    (G,dg),(N,dn)=obs['uv'][2*i:2*i+2]
    assert abs(G+N-100)<1e-8
    p=g/n;l=values['central']['low']
    interval=ratio_range(g,n)
    uv_sum=[(G-dg)/(N+dg),(G+dg)/(N-dg)]  # both must add to 100; dG < dN
    assert dg<=dn
    relax=[(G-dg)/(N+dn),(G+dg)/(N-dn)]
    return dict(G=g,N=n,excess=n-g,cap=p,interval=interval,uv=G/N,uv_sum=uv_sum,
        uv_relaxed=relax,delta=1-p-l,apparent_excess=n*(1-l)-g,
        sensitivity=[sensitivity(v['low'],interval) for v in values['variations']],
        gain=response(l,p),adjusted=[converted(l,d) for d in (1.,2.,4.,8.)],
        UV_sensitivity=sensitivity(values['variations'][-1]['low'],relax))

def combined(ms,plots):
    def check(ls,ps):
        k=max(response(l,p) for l,p in zip(ls,ps))
        occ=[converted(l,k) for l in ls]
        return dict(gain=k,n=occ,g=[v/p for v,p in zip(occ,ps)])
    central=check([v['central']['low'] for v in plots],[v['cap'] for v in ms])
    # Most generous second occupancy when the first sets the lower limit on the gain.
    wide=check([plots[0]['variations'][-1]['low'][1],plots[1]['variations'][-1]['low'][0]],
               [ms[0]['interval'][1],ms[1]['interval'][0]])
    assert wide['g'][1]<1
    return dict(central=central,wide=wide)

def mass_test(obs):
    # Normalize total fluorescent protein to 1. f is the fraction of it bound.
    g,n,c=obs['mass']
    w=obs['apparent']
    pm=obs['apparent_pm']
    def trial(r):
        def mw(f):
            return (f*c*c+(1-f)*g*g+(r-f)*n*n)/(g+r*n)
        def inverse(v):
            return (v*(g+r*n)-g*g-r*n*n)/(c*c-g*g-n*n)
        return dict(r=r,free=mw(0),saturated=mw(1),conditional=inverse(w),
                    shifted=[inverse(w-pm),inverse(w+pm)])
    def ratio(v):return 1+c*(c-v)/(n*(v-n))
    return dict(mw=trial(obs['n'][0]/obs['g'][0]),uv=trial(obs['uv'][1][0]/obs['uv'][0][0]),
               nominal=trial(1),required=ratio(w),required_shift=[ratio(w+pm),ratio(w-pm)])
