"""Offline consistency checks and small exhaustive problems."""
from pathlib import Path
from comparison import *
from interval import inputs,prec,orders,conflict
from rounding import weak
from sharing import completion,matrix
import hashlib
def tests():
    # Euler-Mahonian numbers by direct enumeration through n=7.
    for n in range(2,8):
        assert Counter(disord(t)for t in permutations(range(n)))==counts(n,math.comb(n,2))
    # For a complete set of four artificial intervals check strict/weak orderings by direct enumeration.
    s=[(0,1),(1,1),(2,1),(1,2)]
    g=[(x,0,0,0,0,w)for x,w in s]
    from rounding import signs
    possible=weak(g,0)
    direct=set(signs(u)for u in product(*(range(5*(x-w),5*(x+w)+1)for x,w in s)))
    assert possible==direct
    # The unmeasured-axis calculation also accommodates rounded ties in the reference.
    # Exhaust all weak orders of the reference and two known entries.
    for a in set(signs(x) for x in product(range(4),repeat=4)):
        A=matrix(4,a)
        for t in (-1,0,1):
            lo,hi=completion(A,[0,2],(t,))
            nums=[sum(1+p*q for p,q in zip(a,b))for b in direct_all if b[1]==t]
            assert (lo,hi)==(min(nums),max(nums))
    a,b=inputs(0,0)
    z=orders(prec(a,1));t=orders(prec(b,1))
    h=Counter((x^y).bit_count()for x in z for y in t)
    assert (len(z),len(t),min(h),max(h),sum(h.values()))==(1680,36,4,24,60480)
    assert h=={int(v['discordance']):int(v['order_combinations'])for v in get('histogram')if v['width']=='one'and v['rounding']==v['subtract']=='0'}
    for t in get('intervals'):
        assert int(t['forced_reverse'])<=int(t['min_discordance'])<=int(t['max_discordance'])<=55-int(t['forced_agree'])
    assert [(z['both_majority'],z['both_unanimous'])for z in get('majority')if z['mean_direction']=='-1']==[('8','3')]*4
    assert len(get('source/observations'))==40 and len(get('source/signal'))==25
    v=get('signal_summary')
    for name,values in [('I',(11,42,12,1)),('signal1_standard',(19,134,35,2)),('signal1_matched_primary',(7,12,8,1)),('signal2_standard',(7,6,15,0)),('signal1_two_signals',(8,8,19,1))]:
        r=next(t for t in v if t['set']==name)
        assert tuple(int(r[k])for k in ('groups','agree','reverse','tied'))==values
    for v in get('context'):
        method=v['method']
        r=next(t for t in get('rounding')if t['method']==method)
        s=next(t for t in get('sharing')if t['method']==method)
        assert Q(r['delta_low'])>0
        assert Q(r['delta_low'])<=Q(v['matched_first'])-Q(v['matched_second'])<=Q(r['delta_high'])
        assert Q(s['first_min'])<=Q(v['full_first'])<=Q(s['first_max'])
        assert Q(s['second_min'])<=Q(v['second_min'])<=Q(v['second_max'])<=Q(s['second_max'])
        assert s['attain_both']=='1'
        if method.startswith('merged'):assert Q(s['second_observed_max'])==Q(s['first_subset_min'])==Q(15,2)
    from footrule import foot
    for n in range(2,7):
        points=tuple(permutations(range(n)))
        for m in range(1,n):
            P=tuple(range(m-1,-1,-1))
            f=[sum(abs(i-j)for i,j in enumerate(x))for x in points if tuple(v for v in x if v<m)==P]
            assert foot(n,P)==(min(f),max(f))
    assert [int(r['direct_max'])for r in get('footrule')]==[142,130,257,257]
    print('Checked rank counts, order bounds, rounding ties, missing completions and main conclusions.')
    m=Path('SHA256SUMS.txt')
    if m.exists():
        lines=m.read_text(encoding='utf8').splitlines()
        for line in lines:
            h,k=line.split('  ',1)
            assert hashlib.sha256(Path(k).read_bytes()).hexdigest()==h,k
        print(len(lines),'files verified')
if __name__=='__main__':
    from rounding import signs
    direct_all=set(signs(x)for x in product(range(4),repeat=4))
    tests()
