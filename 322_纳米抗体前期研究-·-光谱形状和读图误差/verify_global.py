"""Rational verification for 2021. No numerical optimizer or third-party package."""
from fractions import Fraction as F
import json
from pathlib import Path
from verify_boxes import verify
root=Path(__file__).resolve().parent
R=json.loads((root/'intervals.json').read_bytes(),parse_float=F)
def pixel(v):
    if v is None:return None
    z=v*F('7.495')
    u=F(round(z*10),10)
    assert abs(z-u)<F('1e-10')
    return u
def panel(name):
    q=R[name]
    assert q['x']==list(range(203,251))
    return {x:[[pixel(l),pixel(h)] for l,h in row] for x,row in zip(q['x'],q['B'])}
def certify(name,groups,delta=F(0),drop=()):
    B=panel(name)
    assert sorted(j for ids,_ in groups for j in ids)==list(range(5))
    for ids,coeff in groups:
        assert len(ids)==len(coeff)
        for x,row in B.items():
            lows=[];highs=[]
            for i,param in zip(ids,coeff):
                if (x,i) in drop:continue
                t,b,g=map(lambda q:F(str(q)),param)
                low,high=row[i]
                assert t>0 and ((low is None)==(high is None))
                if low is None: continue
                assert high>=low
                lows.append(t*(low-delta)+b+g*(x-203))
                highs.append(t*(high+delta)+b+g*(x-203))
            if lows:assert max(lows)<=min(highs),(name,x,ids,float(max(lows)-min(highs)))
    print('PASSED',name,'shapes',len(groups),'extra px',delta,'drop',drop)
def operator(row,op,pair,signs):
    assert sum(op.values())==sum(x*v for x,v in op.items())==0
    return [sum(min(s*v*y for y in row[x][i]) for x,v in op.items())/sum(map(abs,op.values())) for i,s in zip(pair,signs)]
def check():
    verify()
    ids=list(range(5))
    C=[[.19304,0,0],[.18779,2.2115,-.02181],[.19138,2.18929,-.01459],[.37172,.11673,-.01522],[4.05607,16.48585,-.40359]]
    certify('I-C_main',[(ids,C)])
    row=panel('I-D_main')
    h={203:51,232:387,243:-2537,246:2099}
    d=F(1022,2537)
    assert sum(h.values())==sum(k*v for k,v in h.items())==0
    for i,s in ((2,1),(3,-1)):
        value=sum(min(s*v*y for y in row[k][i]) for k,v in h.items())/sum(map(abs,h.values()))
        assert value==d
    D=[[.9642,-11.1526,.1368],[1.0141,-1.8093,-.047],[1,0,0],[F(1556,981),F(-5005,1962),F(29,981)],[7.2565,22.0823,-.5097]]
    certify('I-D_main',[(ids,D)],d)
    a=[[.32253,0,0],[.32536,3.24097,-.03819],[2.35212,12.89061,-.33876]]
    b=[[.78276,0,0],[1.21724,1.76948,-.0377]]
    certify('I-D_main',[([0,2,4],a),([1,3],b)])
    alt=[[.41723,0,0],[.44365,4.57897,-.08858],[.4158,5.18955,-.07128],[.65229,6.42532,-.15479],[3.07102,17.85419,-.46332]]
    certify('I-D_two',[(ids,alt)])
    # Two disjoint witnesses of rank >= 2, even allowing signed factors.
    rg={211:-199,217:595,226:-554,241:158}
    assert min(operator(row,rg,[0,1],[1,-1]))>F('0.025')
    assert min(operator(row,{211:4,217:-5,241:1},[0,1],[1,1]))>1
    assert min(operator(row,{203:30,216:-43,246:13},[2,3],[1,1]))>23
    assert not set(rg).intersection(h)
    # For arbitrary subsets of the weak hits, isolate two necessary omissions.
    # These are conditions on missing readings, not on uncertain values of retained ones.
    strong=panel('I-D_two')
    weak={(x,i) for x in row for i in ids if row[x][i][0]!=None and strong[x][i][0]==None}
    assert len(weak)==14
    assert all(row[x][i]==strong[x][i] for x in row for i in ids if (x,i) not in weak)
    rc={203:9,217:13,242:-191,246:169}
    assert min(operator(row,rc,[0,3],[1,-1]))>F('.039')
    assert min(operator(row,{203:29,217:-43,246:14},[0,3],[1,1]))>23
    assert {(x,i) for x in rg for i in [0,1]} & weak == {(226,0),(226,1)}
    assert {(x,i) for x in rc for i in [0,3]} & weak == {(246,3)}
    # Monotonicity: dropping still more points preserves any feasible fit.
    assert 3*2**(len(weak)-3)==6144
    # Constructive upper bound on the number of omissions.
    omit=[(.405314,0,0),(.426164,4.36072,-.09197),(.42144,4.18349,-.05235),
          (.674146,6.18388,-.1289),(3.072936,16.99973,-.44867)]
    for i in [0,1]:
        dropped=[(226,i),(246,3)]
        assert all(row[x][j][0]!=None and panel('I-D_two')[x][j][0]==None for x,j in dropped)
        certify('I-D_main',[(ids,omit)],drop=dropped)
if __name__=='__main__':check()
