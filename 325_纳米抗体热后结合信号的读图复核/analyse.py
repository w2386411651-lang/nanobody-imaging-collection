"""Interval arithmetic on published figure coordinates. Standard library only."""
import csv,json,math,sys
from itertools import product,combinations
from pathlib import Path
def read(k):
    data=list(csv.reader(Path(k).read_text().splitlines()))[1:]
    return [[r[0],int(r[1]),*map(float,r[2:])] for r in data]
def select(rows,key,positions):
    v=[r for r in rows if r[0]==key and r[1] in positions]
    assert [r[1] for r in v]==list(positions)
    return v
def envelope(rows,pad,zero):
    # zero is the y location representing zero signal. Coordinates increase down.
    return [(i,x,zero-b-pad,zero-a+pad,zero-d-pad,zero-c+pad) for _,i,x,_,_,a,b,c,d in rows]
def sweep(data,pad,zero):
    r=envelope(data,pad,zero)
    # All denominators in this study are separated from zero.
    assert min(p for _,_,p,*_ in r)>0
    return {i:(max(0,m)/q,n/p) for i,x,p,q,m,n in r}
def bands(rows,pad):
    z=rows[0][3]
    s=[sweep(rows,pad,z+offset) for offset in (-1,0,1)]
    signals=envelope(rows,0,z)
    return {str(i):{'centre':(m+n)/(p+q),'reference':(p+q)/2,'treated':(m+n)/2,
          'lo':min(a[i][0] for a in s),'hi':max(a[i][1] for a in s)} for i,x,p,q,m,n in signals}
def spread(v):
    low=max((t['lo'],k) for k,t in v.items());high=min((t['hi'],k) for k,t in v.items())
    return [low[0]-high[0],low[1],high[1]]
def affine(data,pad):
    # Arbitrary intercept f. For each slope k>=0, require max(m_i-k*q_i)<=min(n_i-k*p_i).
    # This test is invariant to the shared axis origin.
    r=envelope(data,pad,data[0][3])
    low=[(0,None,None)];high=[]
    for (i,x,p,q,m,n),(j,y,P,Q,M,N) in product(r,repeat=2):
        if q>P:low.append(((m-N)/(q-P),i,j))
        elif q<P:high.append(((m-N)/(q-P),i,j))
        elif m>N:return dict(ok=False,parallel=[i,j])
    a=max(low,key=lambda t:t[0]);b=min(high,key=lambda t:t[0]) if high else (None,None,None)
    ok=b[0] is None or a[0]<=b[0]+1e-12
    intercept=[max(m-a[0]*q for i,x,p,q,m,n in r),min(n-a[0]*p for i,x,p,q,m,n in r)] if ok else None
    return dict(ok=ok,lower=a,upper=b,intercept=intercept)
def shared_zero(rows,pad):
    # Extremal separation for the prespecified interior contrast 3 vs 6.
    a,b=select(rows,'B',[3,6])
    top3=a[7]-pad;bottom3=a[6]+pad
    bottom6=b[8]+pad;top6=b[5]-pad
    # These sufficient inequalities give a decreasing difference on g>=top3.
    assert top3>bottom3>top6 and top3-bottom3>=bottom6-top6>0
    g=a[3]+1
    left=(g-top3)/(g-bottom3);right=(g-bottom6)/(g-top6)
    return dict(max_ratio3_at_gmax=left,min_ratio6_at_gmax=right,min_gap=right-left,
        uniform_lower=max(0,(right-left)/2),maximal_zero=g,terms=[top3,bottom3,bottom6,top6])
def signal_shift(data,pad,xoverride=None):
    # t_i=F(x_i - shift), r_i=F(x_i). F arbitrary nondecreasing. Strict inequalities only.
    r=envelope(data,pad,data[0][3])
    if xoverride:r=[(i,xoverride.get(i,x),p,q,m,n) for i,x,p,q,m,n in r]
    lo=[];hi=[]
    for (i,x,p,q,m,n),(j,y,P,Q,M,N) in product(r,repeat=2):
        if x<y and (p>Q or m>N):return dict(ok=False,self_conflict=[i,j])
        if n<P:lo.append((x-y,i,j))
        if m>Q:hi.append((x-y,i,j))
    a=max(lo,default=(None,None,None));b=min(hi,default=(None,None,None))
    return dict(ok=not lo or not hi or a[0]<b[0],lower=a,upper=b)
def feasible_shift(data,pad,delta,s):
    r=envelope(data,pad,data[0][3]);items=[]
    for i,x,p,q,m,n in r:
        x+=delta.get(i,0)
        items.extend([(x,p,q),(x-s,m,n)])
    return all(l<=v for (a,l,u),(b,w,v) in product(items,repeat=2) if a<=b)
def critical(test):
    lo=0.;hi=32.
    assert not test(lo) and test(hi)
    for _ in range(48):
        t=(lo+hi)/2
        if test(t):hi=t
        else:lo=t
    return hi
def calc(data):
    v=bands(data,2.5)
    full=[r for r in data if v[str(r[1])]['reference']>=max(a['reference'] for a in v.values())/2]
    return dict(bands=v,gap_relaxed=spread(v),affine=affine(data,2.5),shift=signal_shift(data,2.5),
        strong_reference=[x[1] for x in full],strong_bands_gap=spread(bands(full,2.5)),
        strong_affine=affine(full,2.5))
def compare_ewert():
    e=[tuple(map(float,t)) for t in list(csv.reader(Path('ewert.csv').read_text().splitlines()))[1:]]
    assert len(e)==4 and [x[1] for x in e]==sorted(set(x[1] for x in e))
    a=[(v<u,v+h<u-k) for (_,_,v,h),(_,_,u,k) in combinations(e,2)]
    return dict(ordered=sum(i for i,j in a),guaranteed=sum(j for i,j in a),comparisons=len(a))
def analysis():
    raw=read('pixels.csv');b=select(raw,'B',range(2,7));a=select(raw,'A',range(5,8))
    outer=select(raw,'B',range(2,8));web=read('web_pixels.csv')
    main=calc(b)
    v=main['bands'];s=shared_zero(b,2.5)
    g=275
    lo=max(t[0] for t in sweep(b,2.5,g).values());hi=min(t[1] for t in sweep(b,2.5,g).values())
    evidence={}
    for ex in [0,1,2,3,4,6,8,12,16]:
        h=.5+ex
        w=bands(b,h)
        evidence[str(ex)]=dict(gap=spread(w),affine=affine(b,h),shift=signal_shift(b,h),
             shift_with_boundary=signal_shift(outer,h),r3=w['3'],r6=w['6'])
    delta={2:-1,4:1,5:1,6:-1,7:-1}
    # Post hoc: expand the whole printed vertical extent about its midpoint.
    # Keep the additional 2.5 px separate from this stress.
    dilation={}
    for k in [1,2,3,4]:
        larger=[]
        for t in b:
            r=t[:5]
            for i in (5,7):
                u,v=t[i:i+2];mid=(u+v)/2;half=(v-u)*k/2
                r.extend([mid-half,mid+half])
            larger.append(r)
        limits=bands(larger,2.5)
        common=sweep(larger,2.5,275)
        dilation[str(k)]=dict(gap=spread(limits),r6_minus_r3=limits['6']['lo']-limits['3']['hi'],
            common_at_nominal_zero=[max(u for u,v in common.values()),min(v for u,v in common.values())],
            affine_ok=affine(larger,2.5)['ok'])
    assert feasible_shift(b,2.5,delta,129) and feasible_shift(outer,2.5,delta,129)
    assert not signal_shift(b,2.5)['ok'] and not signal_shift(outer,.5)['ok']
    # Deleting any one position.
    deletion={str(item[1]):{'gap':spread(bands([r for r in b if r!=item],2.5)),
             'affine_ok':affine([r for r in b if r!=item],2.5)['ok']} for item in b}
    robust=[calc(select(k['boxes'],'B',range(2,7))) for k in json.loads(Path('settings.json').read_bytes())]
    assert all(not v0['affine']['ok'] for v0 in robust)
    criticals=dict(affine_extra=critical(lambda e:affine(b,.5+e)['ok']),
      conservative_ratio_extra=critical(lambda e:spread(bands(b,.5+e))[0]<=0))
    span={}
    for tag,allvalues in json.loads(Path('spectral.json').read_bytes()).items():
        spans=[]
        for t,row in allvalues.items():
            h=[row[k][1]-row[k][0] for k in ['red','purple']]
            spans.append([h[0],h[1],h[1]/h[0],max(0,h[1]-5)/(h[0]+5),(h[1]+5)/(h[0]-5)])
        span[tag]=dict(minima=list(map(min,zip(*spans))),maxima=list(map(max,zip(*spans))))
    z=dict(B=main,shared_zero=s,dilation=dilation,at_fixed_zero=dict(gap=lo-hi,largest_lower=lo,smallest_upper=hi),
           stress=evidence,thresholds=criticals,omit=deletion,shift_witness=dict(delta=delta,shift=129),
           alt_settings=dict(n=len(robust),gap_range=[min(t['gap_relaxed'][0] for t in robust),max(t['gap_relaxed'][0] for t in robust)],
            affine_incompatible=sum(not t['affine']['ok'] for t in robust)),
           A=calc(a),A_inside=calc(a[:-1]),B_with_boundary=calc(outer),web=calc(web),spectral_span=span,ewert=compare_ewert())
    return z
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    result=analysis();out=Path('results.json')
    if '--write' in sys.argv:out.write_bytes((json.dumps(result,indent=2,ensure_ascii=False)+'\n').encode())
    else:assert json.loads(out.read_bytes())==json.loads(json.dumps(result))
    print('PASS | ratios, baselines, affine and horizontal comparisons, contrast studies')
