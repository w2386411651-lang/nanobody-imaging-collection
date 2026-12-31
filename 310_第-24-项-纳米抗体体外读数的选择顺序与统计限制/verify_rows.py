"""Independent necessary-shape and exact row deletion checks. Python standard library."""
from pathlib import Path
from math import prod
from fractions import Fraction as F
from itertools import combinations
import json
import hashlib

root = Path(__file__).resolve().parent

def require(condition,message):
    if not condition:raise ValueError(message)

def number(s):
    require(type(s) is str, 'expected a fraction string')
    return F(s)

def readrows(rows):
    out=[]
    for a,r,values in rows:
        v=list(map(number,values))
        out.append((number(a),min(v),max(v)))
    require(all(t>=0 for t,l,h in out),'negative node')
    require(all(a[0]<b[0]for a,b in zip(out,out[1:])),'unordered nodes')
    return out

def shape_obstructions(rows):
    """Each record forbids keeping all its nodes together."""
    cuts=[]
    nodes=range(len(rows))
    for i,j in combinations(nodes,2):
        if rows[i][1]>rows[j][2]:
            cuts.append(('nondecreasing',(i,j)))
    for i,j,k in combinations(nodes,3):
        a,l,u=rows[i];b,m,v=rows[j];c,n,z=rows[k]
        if l*(c-b)+n*(b-a)>v*(c-a):
            cuts.append(('concave',(i,j,k)))
        if a>0 and u*a*(c-b)+z*c*(b-a)<m*b*(c-a):
            cuts.append(('inverse_convex',(i,j,k)))
    for ids in combinations(nodes,4):
        x=[rows[i][0]for i in ids]
        d=[prod(a-b for b in x if b!=a)for a in x]
        v=[rows[i][1 if den<0 else 2]/den for i,den in zip(ids,d)]
        # Upper support along [(x+K)^2/V_i] is A K^2+2 B K+C.
        A=sum(v);B=sum(a*w for a,w in zip(x,v));C=sum(a*a*w for a,w in zip(x,v))
        if min(A,C)<0 or (B<0 and B*B>A*C):
            cuts.append(('quad',ids))
    return cuts

def hitting_sets(rows,cuts):
    n=len(rows)
    for size in range(n+1):
        candidates={o for o in combinations(range(n),size)if all(not set(o).isdisjoint(cut)for label,cut in cuts)}
        if candidates:return size,candidates
    raise RuntimeError('unexpected empty hitting family')

def hull(rows):
    """Increasing concave majorant via upper hull on cumulative lower bounds."""
    x=[r[0]for r in rows]
    floor=[]
    for t,l,u in rows:floor.append(max(l,floor[-1])if floor else l)
    corners=[]
    for i in range(len(x)):
        while len(corners)>1:
            p,q=corners[-2:]
            if (floor[i]-floor[q])*(x[q]-x[p]) < (floor[q]-floor[p])*(x[i]-x[q]):break
            corners.pop()
        corners.append(i)
    h=floor.copy()
    for p,q in zip(corners,corners[1:]):
        for j in range(p+1,q):
            h[j]=floor[p]+(floor[q]-floor[p])*(x[j]-x[p])/(x[q]-x[p])
    return h

def k_interval(rows,keep,order):
    """(x+K) f(x) is affine for a pure single term, quadratic with a slope.
    For each selection of order+1 nodes the corresponding divided difference
    must include zero. At either extreme B + C K >= 0 is necessary.
    This is a relaxation: nonempty intersection is not by itself a certificate.
    """
    lo=F(0);hi=None;lower=upper=None
    for idx in combinations(keep,order+1):
        for sign in [1,-1]:
            w=[F(sign)/prod(rows[i][0]-rows[j][0]for j in idx if i!=j)for i in idx]
            terms=[z*rows[i][2 if z>0 else 1]for i,z in zip(idx,w)]
            b=sum(z*rows[i][0]for i,z in zip(idx,terms))
            c=sum(terms)
            meta={'nodes':list(idx),'difference_sign':sign,
                  'constant':str(b),'K_coefficient':str(c)}
            if not c:
                if b<0:return {'empty':True,'negative_constant':meta}
                continue
            gap=-b/c
            if c>0 and gap>lo:lo,lower=gap,meta
            if c<0 and (hi is None or gap<hi):hi,upper=gap,meta
    empty=hi is not None and (hi<lo or hi<=0)
    return {'empty':empty,'lower':str(lo),'upper':str(hi) if hi is not None else None,
            'lower_proof':lower,'upper_proof':upper}

def verify_submitted_interval(r,rows,keep):
    """Verify each supplied triple independently rather than relying on which bound wins a tie."""
    require(type(r)is dict and set(r)=={'lower','upper'},'K proof fields')
    vals=[]
    for tag in ('lower','upper'):
        bound,i,j,k,s=r[tag]
        value=number(bound);vals.append(value)
        require(i<j<k and {i,j,k}<=set(keep)and s in (1,-1),'invalid K proof nodes')
        X=[rows[t][0]for t in (i,j,k)]
        weights=[s*(X[1]-X[2]),s*(X[2]-X[0]),s*(X[0]-X[1])]
        vals_at_nodes=[rows[t][2 if w>0 else 1]for t,w in zip((i,j,k),weights)]
        terms=[w*v for w,v in zip(weights,vals_at_nodes)]
        require(sum(a*(x+value)for a,x in zip(terms,X))==0,'invalid triple boundary')
        require((sum(terms)>0 if tag=='lower'else sum(terms)<0),'invalid triple direction')
    require(vals[0]>vals[1]or vals[1]<=0,'K overlap')

def evaluate(rows,keep,curve,b=F(0)):
    a,*parameters=map(number,curve)
    require(len(parameters)>=2 and len(parameters)%2==0,'curve format')
    atoms=list(zip(parameters[::2],parameters[1::2]))
    require(b>=0 and all(A>0 and K>0 for A,K in atoms),'invalid mixture term')
    margin=[]
    for i in keep:
        t,l,u=rows[i]
        y=a+b*t+sum(A*t/(K+t)for A,K in atoms)
        margin.append(min(y-l,u-y))
    require(min(margin)>=0,'submitted curve misses an interval')
    return min(margin)

def audit_curve(label,records,rows,item,size):
    omit=tuple(item['omit'])
    require(all(type(i)is int and 0<=i<len(rows)for i in omit),'invalid index')
    require(omit==tuple(sorted(set(omit))) and len(omit)==size,'omit count or order')
    require([records[i][1]for i in omit]==item['sheet_rows'],'sheet row mismatch')
    require([rows[i][0]for i in omit]==list(map(number,item['omit_nm'])),'x mismatch')
    keep=[i for i in range(len(rows))if i not in omit]
    margin=evaluate(rows,keep,item['curve'])
    pure=k_interval(rows,keep,2)
    if item['single'] is True:
        require(len(item['curve'])==3 and not pure['empty'] and item['K_exclusion']is None,
                'missing single-term certificate')
    else:
        require(item['single'] is False and pure['empty'],'missing single-term obstruction')
        verify_submitted_interval(item['K_exclusion'],rows,keep)
    out={'omit':list(omit),'kept_rows':len(keep),'min_margin':str(margin),
         'pure_single':item['single']}
    if not item['single']:
        out['pure_K_obstruction']=pure
        affine=k_interval(rows,keep,3)
        if affine['empty']:
            out['linear_plus_single']={'feasible':False,'K_obstruction':affine}
        else:
            require(label=='E2'and omit==(4,6,7),'unresolved linear + one term case')
            # y=2.9 x+0.9 x/(0.01+x) covers each of 0,1,2,3,5.
            curve=['0','9/10','1/100'];slope=F(29,10)
            slack=evaluate(rows,keep,curve,slope)
            out['linear_plus_single']={'feasible':True,'b':str(slope),'a_amp_K':curve,
                                       'min_margin':str(slack)}
    else:
        out['linear_plus_single']={'feasible':True,'b':'0'}
    return out

def audit(label,records,entry):
    rows=readrows(records)
    cuts=shape_obstructions(rows)
    translations={'nondecreasing':'increasing','inverse_convex':'reciprocal',
                  'concave':'concave','quad':'four'}
    recorded={(v['reason'],tuple(v['indices']))for v in entry['blockers']}
    expect={(translations[t],ids)for t,ids in cuts}
    require(len(recorded)==len(entry['blockers']) and recorded==expect,'blocker mismatch')
    counts={t:sum(label_==t for label_,ids in expect)for t in sorted({q for q,ids in expect})}
    require(counts==entry['counts'],'blocker counts')
    h=hull(rows)
    require(h==list(map(number,entry['majorant'])),'concave majorant mismatch')
    possible=all(t<=u for t,(x,l,u)in zip(h,rows))
    require(entry['increasing_concave_feasible']is possible,'concave feasibility flag')
    require(possible==all(t not in ('nondecreasing','concave')for t,ids in cuts),
            'concavity contradiction')
    size,candidates=hitting_sets(rows,cuts)
    require(type(entry['minimal'])is int and size==entry['minimal'],'minimum hit count')
    verified=[audit_curve(label,records,rows,obj,size)for obj in entry['solutions']]
    require(len(verified)==len(candidates)and {tuple(v['omit'])for v in verified}==candidates,
            'incomplete or duplicate minimal deletion family')
    single=size;example=None
    if not any(v['pure_single']for v in verified):
        single=size+1
        example=audit_curve(label,records,rows,entry['single_example'],single)
        require(example['pure_single'],'missing pure example')
    require(type(entry['single_minimal'])is int and entry['single_minimal']==single,
            'incorrect pure minimum')
    out=dict(n=len(rows),counts=counts,minimum=size,pure_minimum=single,
             increasing_concave_feasible=possible,all_minimum_deletions=verified)
    if example is not None:out['pure_example']=example
    return out

def read(name):
    return json.loads((root/name).read_bytes())

def main():
    d=read('source/published.json')|read('source/extra.json')
    submitted=read('drop.json')
    required={'G1','G2','E1','E2','E3','C1','C2','C3','C4','C5'}
    require(set(d)==required==set(submitted),'inventory mismatch')
    checks={k:audit(k,vals,submitted[k])for k,vals in d.items()}
    files=['source/published.json','source/extra.json','drop.json']
    report={'verified_main':checks}
    if (root/'drop_missing.json').is_file():
        # The starred final entry in worksheet row 8 of E1 is withheld.
        extra=[[x,j,r[:-1]if j==8 else r]for x,j,r in d['E1']]
        require(sum(j==8 for x,j,r in extra)==1,'missing starred source row')
        report['E1_without_starred_cell']=audit('E1',extra,read('drop_missing.json'))
        files.append('drop_missing.json')
    report['sha256']={name:hashlib.sha256((root/name).read_bytes()).hexdigest()for name in files}
    report['main_summary']={'panels':len(d),
         'all_minimal_sets':sum(len(v['all_minimum_deletions'])for v in checks.values()),
         'no_pure_term':sum(not a['pure_single'] for v in checks.values()
                            for a in v['all_minimum_deletions']),
         'no_linear_plus_term':sum(not a['linear_plus_single']['feasible']for v in checks.values()
                                   for a in v['all_minimum_deletions'])}
    (root/'rows_audit.json').write_bytes((json.dumps(report,indent=2)+'\n').encode())
    print('PASS',report['main_summary'])
    for name,entry in checks.items():
        print(name,entry['minimum'],entry['pure_minimum'],
              [a['omit']for a in entry['all_minimum_deletions']])

if __name__=='__main__':
    main()
