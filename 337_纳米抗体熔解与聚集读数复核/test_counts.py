from itertools import product,combinations_with_replacement
from pathlib import Path
import sys,json
from fractions import Fraction as F
from math import inf
from counts import classify,counts,report,band

if not __debug__:raise SystemExit('Run without -O')
data=json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'results.json').read_text())
# Independent sign check. Each extreme of this bilinear difference product
# occurs at endpoints. Enumerate vertices instead of using disjointness.
ivs=list(combinations_with_replacement(range(5),2))
total=0
for a,b,c,d in product(ivs,repeat=4):
    v=[(x-u)*(y-w) for x,y,u,w in product(a,b,c,d)]
    want=('same' if min(v)>0 else 'reverse' if max(v)<0 else
          'tied' if max(v)==min(v)==0 else 'unknown')
    assert classify((a,b),(c,d))==want
    total+=1
assert total==50625
assert classify(((1,1),band(None)),((1,1),(70,70)))=='tied'
assert classify(((3,4),(95,inf)),((5,6),(94,95)))=='unknown'
assert classify(((3,4),(95,inf)),((5,6),(93,94)))=='reverse'
assert classify(((3,4),(95,inf)),((5,6),(95,inf)))=='unknown'
assert report([(F(1),F(4)),(F(2),F(2))])['half']['reverse']==0

def check(r,ref):
    for key,trip in ref.items():
        e=r[key]
        assert [e['same'],e['reverse'],e['unknown']]==list(trip) and e['tied']==0,(key,e)
        assert sum(trip)==e['total']==e['n']*(e['n']-1)//2
def c4(r,*q):check(r,dict(zip(('center','round','half','one'),q,strict=True)))
s=data['primary']
c4(s['hsp'],(11,3,1),(10,3,2),(10,3,2),(9,2,4))
c4(s['complete'],*([(6,0,0)]*4))
c4(s['uninformative'],*([(6,0,9)]*4))
check(s['hsp'],{'pm_round':(9,2,4),'half_round':(10,2,3)})
assert s['hsp']['radius_sup']==4 and s['gap']=={'tm':8,'tagg_at_least':30}
assert s['hsp']['center']['leave_one_out']==[1,3] and s['hsp']['one']['leave_one_out']==[0,2]
assert s['usable_caps']['1']['half']==[1,2] and s['usable_caps']['1']['one']==[0,2]
c4(s['cea'],(0,3,0),(0,3,0),(0,1,2),(0,0,3))
c4(s['jbc'],(13,2,0),(13,2,0),(12,1,2),(9,0,6))
a,b=[data['double_signal'][t] for t in ('S3','S6')]
assert a['nearer_second']+b['nearer_second']==11
assert a['tm_beyond_rounding']+b['tm_beyond_rounding']==1
for z in (a,b):
    assert z['table']['center']==z['both_fig_second']['center']==z['table_tm_second']['center']
check(a['table'],dict(center=(10,0,0),half=(6,0,4)))
check(b['table'],dict(center=(14,1,0),half=(11,0,4)))
check(a['table_tm_first'],dict(center=(6,4,0),half=(4,3,3),one=(3,2,5)))
check(b['table_tm_first'],dict(center=(10,5,0),half=(9,1,5),one=(7,0,8)))
check(a['both_fig_first'],dict(envelope=(4,3,3),envelope_half=(4,2,4),one=(3,3,4)))
check(b['both_fig_first'],dict(envelope=(9,2,4),envelope_half=(7,0,8),half=(9,2,4)))
check(a['both_fig_second'],dict(envelope=(7,0,3)))
check(b['both_fig_second'],dict(envelope=(12,0,3)))
check(data['visible']['left'],{'px4_0deg':(52,22,17),'px6_1deg':(38,13,40)})
check(data['visible']['right'],{'px4_0deg':(26,8,2),'px6_1deg':(21,5,10)})
for d in (s['hsp'],s['jbc'],s['cea'],a['table'],b['table'],a['both_fig_first'],b['both_fig_first']):
    for key in ('reverse','same'):
        assert d['center'][key]>=d['round'][key]>=d['half'][key]>=d['half_round'][key]>=d['one'][key]>=d['one_round'][key]
print('PASS',total,'interval combinations, censoring checks, all panel controls.')
