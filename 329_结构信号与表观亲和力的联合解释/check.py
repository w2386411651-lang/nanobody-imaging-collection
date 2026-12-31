"""Offline audit with standard library alone. Generates no files."""
import csv,json,math,random
from pathlib import Path
if not __debug__:raise SystemExit("Enable assertions.")
q=json.loads(Path('results.json').read_bytes())
rows=list(csv.DictReader(Path("curve.csv").read_text(encoding="utf8").splitlines()))
def near(x,y,eps=1.e-9):assert abs(x-y)<eps,(x,y)
def indicators(d,y,u,t,out):
    l=out['signal']
    near(l,max(0,d-u*y/t)/d)
    near(out['high_low'],max(0,(d-.5)/(u-.5)-y/t))
    near(out['share'],max(0,(t-y)/t))
    if y>=t:assert out['conditional'] is None
    else:near(out['conditional']*(1-y/t),d*l)
def curve(dist):
    # Synthetic, dimensionless test of the aggregate invariance; no measured kinetic traces.
    x=[0.]*len(dist)
    vals=[]
    for c in [0.2,0.8,0.1,0.,1.,0.,0.]:
        for _ in range(200):
            empty=1-sum(x)
            x=[a+.005*(empty*c*p*v-a) for a,(p,_,v) in zip(x,dist)]
            assert min(x)>=0 and sum(x)<=1
            vals.append(sum(x))
    return vals
assert len(rows)==300 and len(q)==3
for i,(e,(num,d,y,h)) in enumerate(zip(q,[(1,.90,.5,.05),(2,.91,.63,.005),(6,.8,.54,.005)])):
    assert int(e['record']['table_row'])==num
    near(e['d'],d);near(e['y'],y)
    cases=e['examples']
    for label,w in cases.items():
        for col,target in ((0,1),(1,d),(2,y)):
            near(sum(r[0]*(r[col] if col else 1) for r in w),target)
        if label=='both':
            near(sum(p for p,a,b in w if a>.5 and b>0),e['joint_any'])
        near(max(abs(a-b) for a,b in zip(curve(cases['all']),curve(w))),0,1.e-12)
    near(e['joint_any_round'],max(0,(d-.005)*2-2+y-h))
    near(e['joint_half_round'],max(0,(d-.005)*2-3+2*(y-h)))
    for j,z in enumerate(e['levels'],1):
        t=j/100
        row=rows[i*100+j-1]
        near(float(row['threshold']),t)
        assert int(row['row'])==num
        for k,a,b,u in [('center',d,y,1),('rounded',d-.005,y+h,1),('stressed',d-.005,(y+h)/.9,1.1)]:
            indicators(a,b,u,t,z[k])
            suffix='' if k=='center' else '_'+k
            near(float(row['low_signal'+suffix]),z[k]['signal'])
            near(float(row['high_cd_low_q'+suffix]),z[k]['high_low'])
        assert z['center']['signal']>=z['rounded']['signal']>=z['stressed']['signal']
        if j>1:assert z['center']['signal']>=e['levels'][j-2]['center']['signal']
    # If the upper bound on one unit's signal is relaxed to d/y, all CD can be from q=1.
    near(y*e['required_multiplier'],d)
print('PASS 300 table rows, thresholds and sensitivities, 9 matching synthetic time series (1400 steps each).')
if Path('index.html').is_file():
    page=Path('index.html').read_text(encoding='utf8')
    assert json.loads(page.split('<script type="application/json" id="data">')[1].split('</script>')[0])==q
    print("PASS embedded data equal saved results.")
