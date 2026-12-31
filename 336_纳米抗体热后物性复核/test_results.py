"""No external libraries required. Check bounds by complete enumeration."""
import sys,json,math
from pathlib import Path
from itertools import product
from bounds import within,bound,exact

if not __debug__:raise SystemExit('Do not disable assertions.')
total=0
for n in range(1,6):
    stats={}
    pairs={}
    sets=range(1<<n)
    for a,b in product(sets,repeat=2):
        pair=(a.bit_count(),b.bit_count())
        pairs.setdefault(pair,set()).add((a&b).bit_count())
        for c,d in product(sets,repeat=2):
            key=pair+(c.bit_count(),d.bit_count())
            val=(b&~(a|c|d)).bit_count()
            stats.setdefault((key,False),set()).add(val)
            if a&~b==0:stats.setdefault((key,True),set()).add(val)
            total+=1
    for (key,m),v in stats.items():
        lo,hi=bound(n,*key,nested=m)
        assert v==set(range(lo,hi+1)) and [lo,hi]==exact(n,*key,nested=m)
    for key,v in pairs.items():
        assert within(n,*key)['both']==[min(v),max(v)]
assert total==1118480
r=json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'results.json').read_bytes())
f=r['figure']
for name,columns,expected,labels in [('A',[15,40],[[15],[40]],['22.1','58.8']),
                                     ('B',[3,23],[[],[]],['2.0','15.6']),
                                     ('C',[1,3],[[1],[3]],['1.5','4.4'])]:
    p=f['panels'][name]
    for color,k,ok,s in zip(('red','orange'),columns,expected,labels):
        q=p[color]
        assert q['label']==s and q['matches_68']==ok
        assert q['columns_to_right']==k and q['grid_2']==[k,k]
        assert [j for j in range(69) if f'{100*j/68:.1f}'==s]==ok
        if name=='B':
            assert q['grid_4']==[k,k]
            assert q['times_068']==float(s)
            assert set(q['visible_thresholds'].values())=={3 if color=='red' else 20}
alt=f['denominators']
assert alt['up_to_68']=={'2.0':[[1,49],[1,50],[1,51]],'15.6':[[5,32],[7,45],[10,64]]}
assert alt['smallest_common']==[147,[3],[23]]
for n in range(1,148):
    possible={math.floor(1000*j/n+.5) for j in range(n+1)}
    assert ({20,156}<=possible)==(n==147)
assert alt['first_equal_multiple']==8
x=r['bounds']
assert x['heating']['nested']==[21,25] and x['heating']['no_link']==[21,40]
assert x['heating_minus_one']['no_link'][0]==20
assert x['grid_2']['lowest_bound']==21 and x['grid_4']['lowest_bound']==17
assert x['heating']['red']['clear_not_restored']==[14,15]
assert x['heating']['orange']['clear_not_restored']==[37,40]
assert x['cooling_visible']['orange']['clear_not_restored']==[17,20]
assert x['cooling_grid']['orange']['clear_not_restored']==[20,23]
# Construct witnesses at the main extrema. Values are anonymous set sizes.
for red,orange,a,b,want in [
    (range(15),range(40),[15],[16,17,18],21),
    (range(15),range(40),[0],[1,2,3],25),
    (range(15),range(15,55),[0],[1,2,3],40)]:
    assert len(set(orange)-set(red)-set(a)-set(b))==want
s=r['areas']
assert s['top']==s['bottom']==s['matched']==31
for k in ('8','10','12','55'):
    item=s[k]
    assert item['share_up_area_down']==6 and item['share_down_area_up']==1
    assert item['below_half']==3
    assert item['lost']+item['gain']+item['unknown']==31
    assert max(b for a,b in item['opposite_ratio_bounds'])<1
assert [s['55'][j] for j in ['lost','gain','unknown','both_up_total_down','both_up_total_up']]==[15,9,7,3,7]
assert [s['10'][j] for j in ['lost','gain','unknown','both_up_total_down','both_up_total_up']]==[17,13,1,4,8]
lo,hi=s['55']['extreme_ratio']
assert .1559<lo<.1561 and .1788<hi<.1789
a=s['extreme']
assert 1.614<a['x']<1.616 and -.563<a['y']<-.562 and .167<a['ratio']<.168
for x,y in product(s['55']['extreme_x'],s['55']['extreme_y']):
    assert lo-1e-12<=(1+y)/(1+x)<=hi+1e-12
for t0,t1,p0,p1 in product((1,5,10), (1,5,10), (.05,.2,.8), (.05,.2,.8)):
    ratio=(p1*t1)/(p0*t0)/(p1/p0)
    assert abs(ratio-t1/t0)<1e-11
print('PASS',total,'four-set configurations, all graph, rounding, interval and denominator checks.')
