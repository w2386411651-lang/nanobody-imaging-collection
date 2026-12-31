"""Offline numerical checks for the local study. Do not use python -O."""
from itertools import combinations_with_replacement,product,permutations
from summarize import inp,get_raw,load_summary,parts
from triplicate import moments,from_variances,paired_bounds,comparisons,bounds,Q
from pathlib import Path
import hashlib

def trial(x,y):
    s=sum(a>b for a in x for b in y)
    v=[sum(a>b for a,b in zip(x,c))for c in permutations(y)]
    assert (s>=5)==(sum(a>b for a,b in zip(sorted(x),sorted(y)))>=2)
    return s,min(v),max(v)
def thresholds():
    # Rational parametrization, sample SDs sqrt(3)*a, sqrt(3)*b.
    count=0
    for t in sorted({Q(i,n) for n in range(1,32)for i in range(1+n//3)}):
        a,b,r=1+3*t*t,4*t,2*(1-3*t*t)
        assert r*r==4*a*a-3*b*b and a>=b>=0
        T=[2*(a+b),2*a+b,max(2*a-b,a+b),a+b,max(2*b-a,(r-b)/2),a-b,b-a,-(r+b)/2,-a-b]
        def ends(s):
            return [(2*s,-s,-s),(s,s,-2*s)]
        X=ends(a)+[((r+3*b)/2,(r-3*b)/2,-r),(r,(-r+3*b)/2,(-r-3*b)/2)]
        candidates=[]
        for x,y,k in product(X,ends(b),[1,-1]):
            assert moments(x)==(0,3*a*a) and moments(y)==(0,3*b*b)
            candidates.append(sorted(k*(i+j)for i in x for j in y))
        assert [max(v[-j] for v in candidates)for j in range(1,10)]==T
        z=sorted(set(T+[-i for i in T]))
        for d in z+[z[0]-1,z[-1]+1]+[(x+y)/2 for x,y in zip(z,z[1:])]:
            observed=[sum(d>j for j in v) for v in candidates]
            assert (min(observed),max(observed))==from_variances(d,3*a*a,0,3*b*b)
            count+=1
    return count

def verify():
    assert __debug__
    c=thresholds()
    U=list(combinations_with_replacement(range(-2,4),3))
    for x,y in product(U,U):
        w,mi,ma=trial(x,y)
        l,h=from_variances(*moments(x),*moments(y))
        assert l<=w<=h and l//3<=mi<=ma<=min(3,h)
        a,u=moments(x);b,v=moments(y)
        # Same T1,T4,T7 thresholds. A paired guarantee of 1,2,3
        # corresponds to at least 3,6,9 cross wins, respectively.
        assert l//3<=mi and ma<=(h+2)//3
    for x,y in product([0,1,2,4],repeat=2):
        for delta in range(-8,9):
            h=paired_bounds(delta,x,0,y)
            l,r=bounds(delta,x,0,y)
            assert h==(l//3,(r+2)//3)
    assert from_variances(6,12,5,12)==(4,7)
    assert [comparisons(x,(3,3,9))for x in [(2,8,8),(4,4,10)]]==[4,7]
    raw,ag=get_raw(),load_summary()
    assert len(raw)==432 and len(ag)==512 and all(moments(v)==ag[k] for k,v in raw.items())
    n=0
    for z,r in zip(inp('source/comparisons'),inp('detail'),strict=True):
        assert z['pair']==r['pair']
        a,b=z['a'],z['b']
        if ag[a][0]<ag[b][0]:a,b=b,a
        l,h=from_variances(*ag[a],*ag[b])
        assert (l,h)==(int(r['low']),int(r['high']))
        if a not in raw:continue
        n+=1
        w,mi,ma=trial(raw[a],raw[b])
        assert l<=w<=h and l//3<=mi<=ma<=(h+2)//3
        assert (w,mi,ma)==tuple(int(r[k])for k in ('wins','min_match','max_match'))
    assert n==1079
    rows={(x['study'],x['filter']):x for x in inp('summary')}
    for k,num in [(('Dal','all'),(380,319,346)),(('Dal','adjacent'),(38,12,18)),
        (('Barykina','all'),(74,30,40)),(('Barykina','no_date'),(72,30,40)),(('Hu_2','all'),(849,704,761))]:
        assert tuple(int(rows[k][f])for f in ('comparisons','baseline','guaranteed'))==num
    for p,ar,ad in [('DC',176,9),('DE',177,12)]:
        for how,target in [('all',ar),('adjacent',ad)]:
            v=[int(r['guaranteed_joint'])for r in inp('joint')if r['panel']==p and r['scope']==how]
            assert v==[target,target]
    assert [r['col']for r in inp('figure_check')if r['fits']=='0']==['F']
    assert [int(r['sharp_low'])for r in inp('optical')]==[7,9,9,9,9,9]*2
    for flag,num in [('0',(337,350,18)),('1',(338,351,18))]:
        assert tuple(sum(int(z[k]) for z in inp('population') if z['nonnegative']==flag)
                     for k in ('indiv_all','min_all','min_adj'))==num
    for flag,corners in [('0',((370,32),(371,31))),('1',((372,33),(373,32)))]:
        sets=[{(int(r['all']),int(r['adjacent']))for r in inp('attainable')
            if r['nonnegative']==flag and r['denominator']=='10000'and r['panel']==p}for p in ['DC','DE']]
        full={(i+k,j+l)for i,j in sets[0]for k,l in sets[1]}
        assert len(full)==(25 if int(flag) else 35)
        assert (min(full),min(full,key=lambda z:z[::-1]))==corners
        assert max(full)==(380,38)
    print('verified:',c,'edge and interval cases,',len(U)**2,'small-grid pairs,',n,'raw pairs')
    m=Path('SHA256SUMS.txt')
    if m.exists():
        items=m.read_text(encoding='utf8').splitlines()
        for row in items:
            sha,f=row.split('  ',1)
            assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==sha, f
        print('verified',len(items),'files')
if __name__=='__main__':verify()
