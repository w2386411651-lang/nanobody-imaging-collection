"""Partial identification with two aggregate measurements. All variables are dimensionless."""
from pathlib import Path
from fractions import Fraction as F
import csv,json,io
def pos(x):return max(0,x)
def lower(d,y,t,u=1,s=F(1,2)):
    """u upper limit per optical contribution; t positive, s strictly below u."""
    if not (0<d<=u and y>=0 and t>0 and 0<=s<u):raise ValueError
    z=y/t
    return dict(signal=pos(1-u*z/d),
                share=pos(1-z),
                conditional=(pos((d-u*z)/(1-z)) if z<1 else None),
                high_low=pos((d-s)/(u-s)-z))
def high_high(d,y,s,t,u=1,v=1):
    """Requires two caps. Both cutoffs use the strict greater-than convention."""
    if not (0<d<=u and 0<y<=v and 0<=s<u and 0<=t<v):raise ValueError
    return pos(pos((d-s)/(u-s))+pos((y-t)/(v-t))-1)
def make(d,y,t,u=1,s=F(1,2)):
    """Extremizers for weak-side bounds, represented as lists of [weight, optical, relative response]."""
    z=y/t
    if z>=1:return [[1,d,y]]
    if z==0:return [[1,d,0]]
    a=min(u,d/z)
    b=(d-z*a)/(1-z)
    return [[z,a,t],[1-z,b,0]]
def joint_case(d,y,t,u=1,s=F(1,2)):
    """Witness for P(optical>s and response<t)."""
    z=y/t
    if z>=1 or d<=s: return [[1,d,y]]
    a=(d-s)/(u-s)
    return [[w,c,h] for w,c,h in [(min(z,a),u,t),(pos(z-a),s,t),
            (pos(a-z),u,0),(1-max(a,z),s,0)] if w>0]
def both_case(d,y,s,t,u=1,v=1):
    """Countermonotone coupling on the two pairs of endpoints."""
    a=pos((d-s)/(u-s))
    b=pos((y-t)/(v-t))
    p=pos(a+b-1)
    return [[w,c,h] for w,c,h in [(p,u,v),(a-p,u,min(t,y)),
             (b-p,min(s,d),v),(1-a-b+p,min(s,d),min(t,y))] if w>0]
def check_witness(w,d,y):
    assert all(p>0 and a>=0 and b>=0 for p,a,b in w)
    assert sum(p for p,a,b in w)==1
    assert sum(p*a for p,a,b in w)==d
    assert sum(p*b for p,a,b in w)==y
def load():
    return list(csv.DictReader(Path("observed.csv").read_text(encoding="utf8").splitlines()))
def build(r):
    d,y=F(r["cd_percent"])/100,F(r["ratio_printed"])
    dh=F(1,200)
    yh=F(1,2*10**len(r["ratio_printed"].split(".")[1]))
    lo,hi=d-dh,y+yh
    alt=dict(all=[[1,d,y]],partial=make(d,y,F(1)),both=both_case(d,y,F(1,2),0))
    for w in alt.values():check_witness(w,d,y)
    z=dict(d=d,y=y,cd_low=lo,y_high=hi,cd_high=d+dh,y_low=y-yh,
           examples=alt,required_multiplier=d/y,
           no_signal_threshold=y/d,delta=d-y,
           joint_any=high_high(d,y,F(1,2),0),
           joint_half=high_high(d,y,F(1,2),F(1,2)),
           joint_any_round=high_high(lo,y-yh,F(1,2),0),
           joint_half_round=high_high(lo,y-yh,F(1,2),F(1,2)),
           min_nonbinding_cd=(d-y)/(1-y))
    z['levels']=[]
    for j in range(1,101):
        t=F(j,100)
        a=lower(d,y,t)
        w=make(d,y,t);check_witness(w,d,y)
        assert sum(p*c for p,c,q in w if q<t)/d==a['signal']
        assert sum(p for p,c,q in w if q<t)==a['share']
        w=joint_case(d,y,t);check_witness(w,d,y)
        assert sum(p for p,c,q in w if c>F(1,2) and q<t)==a['high_low']
        z['levels'].append(dict(t=t,center=a,rounded=lower(lo,hi,t),
            stressed=lower(lo,hi/F(9,10),t,F(11,10)),ratio_margin=lo*t/hi,
            symmetric_limit=pos((lo*t-hi)/(lo*t+hi))))
    return z
def main():
    if not __debug__:raise SystemExit('Run with assertions')
    data=[dict(record=r,**build(r)) for r in load()]
    s=json.dumps(data,ensure_ascii=False,indent=2,default=float,allow_nan=False)
    Path("results.json").write_bytes((s+'\n').encode())
    stream=io.StringIO(newline='')
    out=csv.writer(stream,lineterminator='\n')
    out.writerow(['row','threshold','low_signal','low_fraction','high_cd_low_q','low_signal_rounded',
        'high_cd_low_q_rounded','low_signal_stressed','high_cd_low_q_stressed','symmetric_limit_rounded'])
    for v in data:
        for u in v['levels']:
            a=u['center'];b=u['rounded'];c=u['stressed']
            out.writerow([v['record']['table_row'],*[round(float(x),10) for x in
             (u['t'],a['signal'],a['share'],a['high_low'],b['signal'],b['high_low'],c['signal'],c['high_low'],u['symmetric_limit'])]])
    Path("curve.csv").write_bytes(stream.getvalue().encode())
    print("PASS 3 model records x 100 thresholds. Exact fractional witnesses for both lower bounds.")
if __name__=='__main__':main()
