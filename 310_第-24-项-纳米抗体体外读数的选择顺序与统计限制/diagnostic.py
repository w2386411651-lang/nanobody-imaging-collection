"""Fixed-contrast sensitivity and 16-row t bands. Python standard library only.

No p-value here accounts for selecting the diagnostic contrasts from data.
The exact distributions and limits use t with 2 degrees of freedom:
F(t) = (1 + t/sqrt(2+t*t))/2. Numerical t and p are for display only.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import lcm, sqrt
from pathlib import Path
import argparse
import json
import sys


ROOT = Path(__file__).resolve().parent
PERMS = tuple(permutations(range(3)))
SPECS = {'G1':([0,2,4,6],[-1,6,-25,20]),'G2':([0,2,4,7],[-7,15,-18,10])}
TAIL = F(1,20)/16/2
RATIO = 1-2*TAIL
T2 = 2*RATIO**2/(1-RATIO**2)


def require(test,msg):
    if not test:
        raise ValueError(msg)


def read(path):
    def unique(pairs):
        d = dict(pairs)
        require(len(d)==len(pairs),'duplicate JSON key')
        return d
    return json.loads(path.read_text(encoding='utf-8-sig'),object_pairs_hook=unique)


def normalizer(rows):
    """Return abscissae, integer observations, and common denominator."""
    require(len(rows)==8 and all(len(t)==3 and len(t[2])==3 for t in rows),'array shape')
    x = [F(t[0]) for t in rows]
    require(x[0]==0 and all(a<b for a,b in zip(x,x[1:])),'abscissae')
    y = [[F(v) for v in t[2]] for t in rows]
    require(not any(y[0]),'expected a zero reference row')
    d = lcm(*(v.denominator for row in y for v in row))
    return x,[[int(v*d) for v in row] for row in y],d


def contrast_valid(x,idx,w):
    """Check w against the entire shape class, including the linear term."""
    require(idx[0]==0 and x[0]==0 and len(idx)==len(w)==4 and sum(w)==0,'bad contrast')
    xx = [x[i] for i in idx[1:]]
    # The numerator of sum w_i*x_i/(K+x_i) is a*K^2+b*K+c.
    a = sum(z*v for z,v in zip(xx,w[1:]))
    b = sum(z*v*(sum(xx)-z) for z,v in zip(xx,w[1:]))
    c = -w[0]*xx[0]*xx[1]*xx[2]
    require(a>=0 and c>=0 and (b>=0 or b*b<=4*a*c),'invalid fixed contrast')
    return [str(v) for v in (a,b,c)]


def contrast_rows(y,idx,w):
    weights = dict(zip(idx,w))
    return [[v*weights.get(i,0) for v in row] for i,row in enumerate(y)]


def columns(z,digits):
    pi = [PERMS[0],PERMS[0]]+[PERMS[i] for i in digits]
    return tuple(sum(row[p[j]] for row,p in zip(z,pi)) for j in range(3))


def stats(z):
    """All numbers share denominator d. Sample variance is J/(6*d^2)."""
    a,b,c = z
    s = a+b+c
    j = 3*(a*a+b*b+c*c)-s*s
    # A signed sum is no larger than the original iff the sum on the
    # flipped subset is nonnegative. Include the empty subset and all ties.
    flips = sum(v>=0 for v in (0,a,b,c,a+b,a+c,b+c,s))
    return s,j,flips


def describe(z,d,digits):
    s,j,flips = stats(z)
    require(s<0 and j>0,'t diagnostic assumes negative mean and nonzero SD here')
    # t^2 = 2*s^2/J, and t/sqrt(2+t^2) = s/sqrt(J+s^2).
    t2 = F(2*s*s,j)
    p = (1+s/sqrt(j+s*s))/2
    sign_sums = [sum(x*t for x,t in zip(z,mask)) for mask in product((1,-1),repeat=3)]
    require(sum(v<=s for v in sign_sums)==flips,'sign check')
    return dict(alignment=list(digits),weighted_sums_exact=[str(F(v,d)) for v in z],
                weighted_sums=[float(F(v,d)) for v in z],mean_exact=str(F(s,3*d)),
                sample_variance_exact=str(F(j,6*d*d)),sample_sd=sqrt(F(j,6*d*d)),
                t_squared_exact=str(t2),t=-sqrt(t2),p_lower_tail=p,
                flips_at_least_as_extreme=flips,flip_p=flips/8)


def diagnostic(x,y,d,idx,w):
    poly = contrast_valid(x,idx,w)
    z = contrast_rows(y,idx,w)
    # Align the smallest signed contribution in each row with all other
    # smallest contributions, and similarly for larger ones. Every pairwise
    # cross term is thereby maximized (rearrangement inequality).
    require(not any(z[1]),'rearrangement assumes the anchored row has weight zero')
    order = [PERMS.index(tuple(sorted(range(3),key=lambda j:row[j]))) for row in z[2:]]
    worst = columns(z,order)
    raw = (0,)*6
    original = columns(z,raw)
    s0 = sum(original)
    require(s0<0,'negative direction required')
    total = 0
    count_below = count_equal = 0
    flips = Counter()
    distribution = Counter()
    examples = {}
    # Enumerate all 46,656 labels. Inactive rows still contribute their
    # correct multiplicities. Cache repeated triples to keep this cheap.
    cache = {}
    for choices in product(range(6),repeat=6):
        vals = columns(z,choices)
        if vals not in cache:
            cache[vals] = stats(vals)
        s,j,f = cache[vals]
        require(s==s0 and j>0,'changed mean or zero contrast variance')
        flips[f] += 1
        distribution[j] += 1
        examples.setdefault(j,(vals,choices))
        # Exact one-sided 0.05 crossing with two degrees of freedom.
        delta = 100*s*s-81*(j+s*s)
        count_below += delta>0
        count_equal += delta==0
        total += 1
    require(total==6**6 and stats(worst)[1]==max(distribution),'exhaustion or rearrangement failed')
    # Every possible column lies between the two row-wise extremes. On the
    # supplied data even the most positive column is strictly negative.
    col_lo,col_hi = F(sum(map(min,z)),d),F(sum(map(max,z)),d)
    if col_hi<0:
        require(flips=={1:total},'sign histogram contradicts column upper bound')
    smallest = min(distribution)
    vals,choices = examples[smallest]
    best = describe(vals,d,choices)
    largest = describe(worst,d,order)
    return dict(row_indices=idx,weights=w,numerator_descending=poly,
                possible_column_range_exact=[str(col_lo),str(col_hi)],
                original=describe(original,d,raw),n_alignments=total,
                min_variance=best,max_variance_rearrangement=largest,
                alignments_at_min_variance=distribution[smallest],
                alignments_at_max_variance=distribution[max(distribution)],
                n_distinct_variances=len(distribution),
                t_range=[best['t'],largest['t']],
                unadjusted_p_range=[best['p_lower_tail'],largest['p_lower_tail']],
                p_below_005=count_below,p_equal_005=count_equal,p_above_005=total-count_below-count_equal,
                sign_flip_denominator=8,
                unadjusted_flip_histogram={str(k):v for k,v in sorted(flips.items())})


def bands(rows,x,y,d,witness):
    trials = {}
    for label,item in witness.items():
        k,a,b = (F(item[t]) for t in ('k','A','base'))
        require(k>0 and a>=0,'invalid single-term witness')
        trials[label] = [b+a*z/(k+z) for z in x]
    summary = {}
    bands = []
    for i,yy in enumerate(y):
        s,j,_ = stats(yy)
        m = F(s,3*d)
        variance = F(j,6*d*d)
        se2 = variance/3
        radius2 = T2*se2
        bands.append(dict(source_row=rows[i][1],x=str(x[i]),mean_exact=str(m),
                          sample_variance_exact=str(variance),se_squared_exact=str(se2),
                          radius_squared_exact=str(radius2),
                          interval=[float(m)-sqrt(radius2),float(m)+sqrt(radius2)],
                          zero_sd=not bool(j)))
    for label,values in trials.items():
        outside,needed = [],[]
        for i,predicted in enumerate(values):
            se2 = F(bands[i]['se_squared_exact'])
            error2 = (predicted-F(bands[i]['mean_exact']))**2
            if error2>F(bands[i]['radius_squared_exact']):
                outside.append(rows[i][1])
            if se2:
                needed.append((error2/se2,rows[i][1]))
        maximum,at = max(needed)
        summary[label] = dict(exactly_inside_all_rows=not outside,failed_rows=outside,
                              predictions_exact=list(map(str,values)),
                              largest_standardized_distance_nonzero_sd=sqrt(maximum),
                              squared_distance_exact=str(maximum),limiting_source_row=at)
    require(any(v['exactly_inside_all_rows'] for v in summary.values()),
            'no supplied band-compatible single term, cannot infer infeasibility')
    return dict(rows=bands,zero_sd_source_rows=[v['source_row'] for v in bands if v['zero_sd']],
                single_term_checks=summary)


def run(data,witness):
    require(set(data)==set(SPECS),'unexpected source groups')
    result = dict(df=2,bonferroni_rows=16,nominal_joint_coverage='19/20',
                  tail_probability=str(TAIL),critical_t_squared_exact=str(T2),critical_t=sqrt(T2),
                  alternative='negative mean of sum w_i y_i',
                  row_order='first nonzero row fixed, then six lexicographic permutation indices from 0',
                  assumptions=[
                      'Each nondegenerate row needs three independent identically distributed normal observations. Cross-row independence is unnecessary for Bonferroni coverage.',
                      'A zero row is checked as a fixed reference. Zero observed spread alone cannot establish a structural zero.',
                      'Each contrast t calculation separately requires three iid normal contrast values. Marginal normal rows alone do not guarantee this.',
                      'Origin flips require joint invariance under the permitted sign changes around shape-compatible centers.',
                      'Contrasts were chosen after viewing the data. All contrast results are unadjusted diagnostics.',
                      'Alignment frequencies count possibilities with no probability model on identities.'],
                  groups={})
    for key,(idx,w) in SPECS.items():
        rows = data[key]
        x,y,d = normalizer(rows)
        checks = {k:witness[k] for k in (key+'_band',key+'_pair')}
        for v in checks.values():
            require(v['key']==key and not v['drop'],'wrong witness set')
        result['groups'][key] = dict(contrast=diagnostic(x,y,d,idx,w),
                                     simultaneous=bands(rows,x,y,d,checks))
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--data',type=Path,default=ROOT/'source'/'published.json')
    cli.add_argument('--witness',type=Path,default=ROOT/'witness.json')
    cli.add_argument('--report',type=Path,default=ROOT/'diagnostic.json')
    args = cli.parse_args()
    require(args.report.resolve() not in {p.resolve() for p in (args.data,args.witness,Path(__file__))},
            'output overlaps input')
    result = run(read(args.data),read(args.witness))
    args.report.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print('Simultaneous critical t:',result['critical_t'])
    for key,info in result['groups'].items():
        a = info['contrast']
        print(key,'column order',a['original'])
        print('Range',a['t_range'],a['unadjusted_p_range'],'p < .05',a['p_below_005'],
              'flip counts',a['unadjusted_flip_histogram'])
        print('Rearrangement',a['max_variance_rearrangement'])
        for name,item in info['simultaneous']['single_term_checks'].items():
            print(name,'fits',item['exactly_inside_all_rows'],'max |t|',
                  item['largest_standardized_distance_nonzero_sd'])


if __name__=='__main__':
    try:
        main()
    except (OSError,ValueError,KeyError,ArithmeticError,TypeError) as exc:
        sys.exit(f'REJECT. {exc}')
