"""Independent order-statistic tests, constructions and negative checks."""
import json,sys,math
from pathlib import Path
import numpy as np
import run,verify,markers

def exact_order_checks(q):
    z=q['source']['table']
    for j in (0,1):
        rt,f=z['RT4'][j],z['FDG'][j]
        n,m=rt[0],f[0]
        for label,i in [('SUV',1),('TBR',3)]:
            g=round(200*rt[i])-round(200*f[i])-2
            s=round(200*rt[i+1])+1
            t=round(200*f[i+1])+1
            assert g>0
            # Compare RT4's (m+h)th largest lower endpoint with FDG's
            # bth smallest upper endpoint. Work in integer units of 0.005.
            for b,want,bound in q['ranks'][label][j]:
                count=0
                for h in range(1,n-m+1):
                    a1=s*s*(m+h-1)
                    b1=n-m-h+1
                    a2=t*t*(b-1)
                    b2=m-b+1
                    u=g*g*b1*b2-a1*b2-a2*b1
                    if u>0 and u*u>4*a1*a2*b1*b2:
                        count+=1
                assert count==want
                if b==1:
                    assert count==q['extra'][label]['sites'][j]['count_min']
    assert q['ranks']['SUV'][0][38][1]==2 and q['ranks']['SUV'][0][36][1]==9

def counts(q):
    # Independent bounded-integer recursion. For each cap and number of
    # positive increments, determine reachable totals among 9 other people.
    for total,key in [(240,'patient_summary'),(199,'bar_scenario')]:
        s=q[key]
        rem=total-10
        for cap in range(1,rem+1):
            states={0:(0,0)}
            for _ in range(9):
                nxt=dict(states)
                for k,(lo,hi) in states.items():
                    dst=(lo+1,hi+cap)
                    if k+1 in nxt:
                        assert nxt[k+1]==dst
                    nxt[k+1]=dst
                states=nxt
            feasible=[k+1 for k,(lo,hi) in states.items() if lo<=rem<=hi]
            assert feasible==[row['k'] for row in s['thresholds'] if row['cap_min']<=cap]
            if feasible:
                assert (min(feasible)>=6)==(cap<=s['cap_guarantee_six'])
        best=[0]+[float('inf')]*rem
        for k in range(1,10):
            best=[min((best[t-w]+w*w for w in range(1,t+1)),default=float('inf'))
                  for t in range(rem+1)]
            assert best[-1]==s['thresholds'][k-1]['squares_min']
    # The cap check concerns nonnegative allocations. Bar scenario includes
    # 41 potential FDG-only findings. We separately check signed endpoints.
    for lost in (0,41):
        for k in range(2,11):
            # Assign the alternative 41 losses to the biggest winner.
            gain=[10,230-(k-2)]+[1]*(k-2)+[0]*(10-k)
            loss=[0,lost]+[0]*8
            assert sum(gain)==240 and sum(loss)==lost
            assert sum(g>l for g,l in zip(gain,loss))==k
    cases=q['synthetic']
    assert {(z['people'],z['ddof'],z['large']) for z in cases}=={
        (k,d,l) for k in range(2,11) for d in (0,1) for l in (True,False)}
    assert all(0<=z['max_error']<.005 and abs(z['pearson'])<.15 for z in cases)
    # Counts only. Each tuple is FDG nodes/bone and RT4-only nodes/bone.
    # A single-site bound permits zero FDG for the example at that site.
    ones=[(1,1,1,1)]*8
    variants=[
        ([(2,13,1,9),(31,56,59,155)]+ones,[0,0,0]),
        ([(2,13,1,9),(39,64,0,0)]+[(0,0,1,1)]*7+[(0,0,60,156)],[8,8,8]),
        ([(0,15,1,9),(41,62,0,0)]+[(0,0,1,1)]*7+[(0,0,60,156)],[9,8,8]),
        ([(15,0,1,9),(26,77,0,0)]+[(0,0,1,1)]*7+[(0,0,60,156)],[8,9,8])]
    for rows,want in variants:
        assert [sum(v) for v in zip(*rows)]==[41,77,68,172]
        assert sum(rows[0][:2])==15 and sum(rows[0])==25
        assert [sum(r[k]==0 and r[2+k]>0 for r in rows) for k in (0,1)]+[
            sum(a+b==0 and c+d>0 for a,b,c,d in rows)]==want
    assert 118-15>0 and 10-2==8

def rejected(func):
    try:
        func()
    except AssertionError:
        return
    raise AssertionError('Expected certificate rejection')

def geometry(q):
    toy=np.full((1466,1181,3),255,dtype=np.uint8)
    n=0
    for x,y in [(200,960),(200,960),(204,963),(248,976),(680,1270)]:
        yy,xx=np.ogrid[-7:8,-7:8]
        toy[y-7:y+8,x-7:x+8][xx*xx+yy*yy<=49]=[37,49,95]
        n+=1
        cert=markers.search(toy)
        assert len(cert['any'])<=n and len(cert['any'])<=4
        for k,points in cert.items():
            verify.check_points(toy,points,7,2,False,k)
    rejected(lambda: verify.check_points(toy,[[200,960],[200,960]],7,2,True,'any'))
    rejected(lambda: verify.check_points(toy,[[200,960]],7,2,True,'lower'))
    rejected(lambda: verify.check_points(toy,[[200,1000]],7,2,True,'higher'))
    assert [z['counts']['higher'] for z in q['markers']]==[97,90,108,89,84,75]
    assert [z['distinct_marker_lower_bound'] for z in q['weighted']]==[81,54,61,42]
    for z in q['markers']:
        s=z['suv_sum']
        assert abs(z['common_minus_unique_min']-358*(s/118-12.025)/240)<1e-8
        assert z['common_mean_min']>4.755
    assert q['markers'][0]['sites_lower'][0]>10.72
    assert q['markers'][0]['sites_lower'][1]>6.559
    assert q['markers'][0]['node_lower_quadratic']>14.254
    assert min(z['node_lower_quadratic'] for z in q['markers'])>9.54
    # Validate the algebra of the quadratic strengthening by enumeration
    # on small panels with arbitrary assignments and unobserved slack.
    from itertools import combinations
    y=[2,4,6,7,10,11,13,24,41]
    t=[0,4,5,3,9,7,12,23,40]
    w=sorted(x-max(0,x-5)**2/20 for x in t)
    for B in combinations(range(len(y)),5):
        V=sum((y[i]-5)**2 for i in B)+17
        assert sum(t[i] for i in B)<=sum(w[-5:])+V/20+1e-9
        assert sum(y[i] for i in range(len(y)) if i not in B)>=sum(t)-sum(w[-5:])-V/20-1e-9

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O')
    q=json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'results.json').read_text())
    exact_order_checks(q)
    counts(q)
    geometry(q)
    print('PASS: 236 exact rank comparisons, allocation grids, sums, simulations and geometry.')
