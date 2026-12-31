"""Check the moment-only guarantees against the published individual values."""
from summarize import *
from triplicate import _relations
from decimal import Decimal, localcontext
from itertools import product

def truth(a,b):
    # All 9 comparisons are dependent. With a specified matching, there are only 3 pairs.
    n=sum(x>y for x in a for y in b);t=sum(x==y for x in a for y in b)
    counts=[sum(x>y for x,y in zip(a,c))for c in permutations(b)]
    assert sum(counts)==2*n
    return n,t,min(counts),max(counts),counts[0]
def rounded(x,sq,k=3):
    # Stress test with step set by the original order of magnitude, before rounding.
    # An exact zero is retained as zero rather than assigned an arbitrary decimal place.
    if x==0:return Q(0),Q(0)
    with localcontext()as ctx:
        ctx.prec=65
        val=Decimal(x.numerator)/Decimal(x.denominator)
        if sq:val=val.sqrt()
        ulp=Decimal(1).scaleb(val.adjusted()+1-k)
        a=Q(val.quantize(ulp));h=Q(ulp)/2
        return a-h,a+h

def worst5(delta,r,s):
    # Max T5 over the SD box occurs at a corner or at an endpoint on the diagonal.
    points=list(product(r,s))
    a=max(r[0],s[0]);b=min(r[1],s[1])
    if a<=b:points.extend([(a,a),(b,b)])
    return all(_relations(delta,max(x,y)**2,min(x,y)**2)[4]>0 for x,y in points)

def detail():
    data=load_summary();raw=get_raw();zs=inp('source/comparisons');locked=inp('bounds')
    assert hashlib.sha256(Path('bounds.csv').read_bytes()).hexdigest()=='73416f35be510744d93e298875fefbd8ceeb4448b9d6e6e94077cf6d63e11f51'
    scope={};dsets=set();rows=[];cond=[]
    for z in zs:
        scope.setdefault((z['panel'],z['index']),set()).update([data[z['a']][0],data[z['b']][0]])
    for z,t in zip(zs,locked,strict=True):
        assert t['pair']==z['pair']
        a,b=z['a'],z['b']
        if data[a][0]<data[b][0]:a,b=b,a
        (x,u),(y,v)=data[a],data[b]
        tie=x==y;d=x-y;p=z['panel']
        assert int(tie)==int(t['tie'])
        adj=int(not tie and not any(y<w<x for w in scope[p,z['index']]))
        key=tuple(sorted([tuple(sorted(raw[k]))if k in raw else data[k]for k in (a,b)]))
        tag=(t['study'],key)
        uniq=int(tag not in dsets);dsets.add(tag)
        L,H=int(t['low']),int(t['high']);paired=int(t['paired_min'])
        exact=int(L>=5);simple=int(3*d*d>max(u,v))
        assert simple<=exact
        l1=rounded(x,False)[0]-rounded(y,False)[1]
        r,s=rounded(u,True),rounded(v,True)
        safe=int(worst5(l1,r,s))
        assert safe<=exact
        vals=['']*5
        if a in raw:
            n,ties,mx,my,match=truth(raw[a],raw[b])
            assert L<=n<=H and paired<=mx<=my<=int(t['paired_max'])
            assert (n>=5)==(sum(c>f for c,f in zip(sorted(raw[a]),sorted(raw[b])))>=2)
            vals=[n,ties,mx,my,match if p.startswith('B')else '']
        rows.append((t['pair'],t['study'],p,z['index'],z['flag'],int(tie),adj,uniq,L,H,t['cantelli'],t['coordinate'],t['baseline'],simple,exact,safe,paired,t['nonnegative_all'],t['pop_low'],*vals))
    put('detail','pair study panel index flag tie adjacent unique low high cantelli coordinate baseline maxsd exact round3 paired_min nonnegative_all pop_low wins ties min_match max_match by_id',rows)

def calculate(rs):
    observed=rs[0]['wins']!=''
    def n(field,minimal):return sum(int(x[field])>=minimal for x in rs)
    def counts(f):return sum(f(x)for x in rs)
    v=[len(rs),n('cantelli',5),n('coordinate',5),n('baseline',5),n('maxsd',1),n('exact',1),n('round3',1),n('pop_low',5),n('low',9),n('paired_min',2),
       counts(lambda x:x['low']==x['high']),counts(lambda x:int(x['high'])<5),n('nonnegative_all',1)]
    if observed:
        v.extend([n('wins',5),n('wins',9),n('ties',1),counts(lambda x:2*int(x['wins'])+int(x['ties'])<9),
           n('min_match',2),n('max_match',2),n('by_id',2)if rs[0]['by_id']else '',
           counts(lambda x:int(x['wins'])==int(x['low'])),counts(lambda x:int(x['wins'])==int(x['high']))])
    else:v.extend(['']*9)
    return v
def summarize():
    d=inp('detail');summary=[];hist=[]
    for key in list(parts)+sorted(set(t['panel']for t in d)):
        series=[r for r in d if key in (r['study'],r['panel'])]
        for name,test in [('all',lambda t:True),('adjacent',lambda t:t['adjacent']=='1'),('unique',lambda t:t['unique']=='1'),
          ('no_date',lambda t:'date'not in t['flag']),('no_first',lambda t:not t['flag']),
          ('no_flag',lambda t:not t['flag']),('no_summary_issue',lambda t:'reported_two'not in t['flag']),
          ('nonneg',lambda t:t['nonnegative_all']=='1'),('no_equal_values',lambda t:t['ties']=='0')]:
            sub=[r for r in series if r['tie']=='0' and test(r)]
            if not sub:continue
            if name=='no_first'and key not in ('Barykina','B_cross'):continue
            if name=='no_date'and key not in ('Barykina','B_cross'):continue
            if name=='no_flag'and key!='Liu':continue
            if name=='no_summary_issue'and key!='Liu':continue
            summary.append([key,name,*calculate(sub)])
            if name in ('all','adjacent'):
                for (lo,hi,w),n in sorted(Counter((r['low'],r['high'],r['wins'])for r in sub).items()):
                    hist.append([key,name,lo,hi,w,n])
    put('summary','study filter comparisons cantelli coordinate baseline maxsd guaranteed rounded3 popsd nine guaranteed_matched fixed_count never_majority nonnegative observed_majority observed_nine any_tie opposite_midrank min_match_two max_match_two recorded_two at_lower at_upper',summary)
    put('distribution','study filter low high observed comparisons',hist)
    print('within bounds',sum(bool(t['wins'])for t in d),'comparisons including equal means')
if __name__=='__main__':
    detail();summarize()
