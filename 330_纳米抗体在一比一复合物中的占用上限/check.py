"""Certificate audit independent of curve extraction; runs with standard library only."""
from pathlib import Path
from itertools import product
import json,csv,math
if not __debug__:raise SystemExit('Run with assertions enabled.')
q=json.loads(Path('results.json').read_bytes())
r=json.loads(Path('crosscheck.json').read_bytes())
d=q['observed']
def rows(n):return list(csv.DictReader(Path(n).read_text(encoding='utf8').splitlines()))
def near(a,b,eps=1e-9):
    assert abs(a-b)<=eps,(a,b)
def avg(x):
    a,b=0.,0.
    for (l,u),(h,v) in zip(x,x[1:]):
        area=(u+v)*(h-l)/2
        a+=area
        b+=area*((h+l)/2)+(h-l)**2*(v-u)/12
    return a,b/a
def clip(trace,t):
    for j,((a,b),(x,y)) in enumerate(zip(trace,trace[1:])):
        if a<=t<=x:
            end=(t,b+(t-a)/(x-a)*(y-b))
            return trace[:j+1]+[end],[end]+trace[j+1:]
    raise ValueError()
for i,k in enumerate('BC'):
    m,z,f=q['mixtures'][i],q['plots'][i],q['moments'][i]
    g,n=(9.35,12.66) if i==0 else (7.02,14.93)
    near(m['cap']*n,g)
    near(1-m['cap'],float(rows('areas.csv')[i]['molar_free_min']))
    near(m['cap']+m['delta']+z['central']['low'],1.)
    near(m['uv'],[44.27/55.73,32.48/67.52][i])
    trace=[(float(t['s_display']),float(t['nanobody_pixels'])) for t in rows('traces.csv') if t['panel']==k]
    low,high=clip(trace,2.535)
    near(avg(low)[0]/avg(trace)[0],z['central']['low'],.0003)
    near(avg(trace)[1],f['n'],.0004)
    near(f['cap'],(1.72*(n-g)+3.35*g)/n)
    assert f['cap']<f['n'] and f['lim'][-1][0]>f['ceilings'][-1]
    for scenario,key in [('uv_relaxed','uv_grid'),('uv_sum','uv_sum_grid')]:
        upper=m[scenario][1]
        for mult,value in enumerate(f[key]):
            near(value,1.72+1.63*upper+mult*(.042-.016*upper))
        assert f['lim'][-1][0]<f[key][-1]<f['lim'][-1][1]
    assert r[k]['mean_range'][0]>f['ceilings'][-1]
    assert z['missing'][0]==[] and max(z['variations'][-1]['low'])+max(m['interval'])<1
    near(f['implied_n']*3.35+(1-f['implied_n'])*1.72,f['n'])
    near(f['implied_g']*3.35+(1-f['implied_g'])*2.84,f['g'])
    assert f['implied_n']*n>g
    alt=q['alternative']['example'][i]
    near(alt['n']*n,alt['g']*g*q['alternative']['scale'])
    assert .0<alt['n']<1 and 0<alt['g']<1
    near(q['alternative']['centers'][i]['multiplier'],f['implied_n']*n/(g*f['implied_g']))
    l=z['central']['low']
    for gain in (m['gain'],q['combined']['central']['gain']):
        p=g/n if gain==m['gain'] else q['combined']['central']['n'][i]
        near((1-p)/(1-p+p*gain),l)
        assert p*n<=g+1e-10
    gw=m['sensitivity'][-1]['required']
    grid=[(1-p)/(p*l/(1-l)) for p,l in product(m['interval'],z['variations'][-1]['low'])]
    near(gw[0],min(grid));near(gw[1],max(grid))
assert q['mixtures'][0]['sensitivity'][-1]['required'][0]>q['mixtures'][1]['sensitivity'][-1]['required'][1]
w=q['mass']
for key in ['mw','uv','nominal']:
    v=w[key]
    for occupancy,target in [(0,v['free']),(1,v['saturated']),(v['conditional'],34.26)]:
        weights=[1-occupancy,v['r']-occupancy,occupancy]
        sizes=[26.9,15.2,42.1]
        near(target,sum(k*mass**2 for k,mass in zip(weights,sizes))/sum(k*mass for k,mass in zip(weights,sizes)))
print('PASS trace integration, stoichiometry, two-region bounds, mass and calibration examples.')
z=q['axis_audit']
assert len(rows('axes.csv'))==14 and max(z['errs']['empirical'])<2 and max(z['errs']['B_log'])<1
assert sum(t>8 for t in z['errs']['ratio'])==9 and min(z['errs']['mixture'])>80
v=[p[1] for p in z['b1'][:9]]
h=-z['axis']['B']['y'][0]
def lohi(x):
    return [max(0,y-x/h) for y in v],[min(1,y+x/h) for y in v]
def ok(top,x):
    l,u=lohi(x)
    b=min(u)
    # Largest permissible baseline is most favorable for upper caps.
    return all(max(l[:i+1])<=min(u[i],b+(top-b)*c/100) for i,c in enumerate(d['x'][:9]))
for t,eps in z['minimum_px'].items():
    assert ok(float(t),eps+.0001) and not ok(float(t),eps-.0001)
for pad,s in z['sensitivity'].items():
    pad=float(pad)
    l,u=lohi(pad)
    assert s['incompatible']==[i+1 for i,t in enumerate(l) if t*100>d['x'][i]]
    assert bool(s['fixed_top'])==ok(1.,pad)
    if s['affine']:
        k,_,intercept=s['affine']
        for (_,py),(_,qy) in zip(z['A'][:9],z['B'][:9]):
            assert abs(-qy+k*py-intercept)<=pad*(1+k)+1e-8
for pad,ranges in z['optical'].items():
    eps=float(pad)/h
    for example in ranges:
        if example is None:continue
        bias,k=example['base'],example['minimum']
        f=example['values']
        assert all(0<=x<=y<=1 for x,y in zip(f,f[1:]))
        for j,p in enumerate(f):
            assert p<=d['x'][j]/100+1e-8
            signal=(k*p+bias*(1-p))/(k*p+1-p)
            assert abs(v[j]-signal)<eps+1e-8
print('PASS 14 A positions, 9 B positions, response calibration and optical counterexamples.')
