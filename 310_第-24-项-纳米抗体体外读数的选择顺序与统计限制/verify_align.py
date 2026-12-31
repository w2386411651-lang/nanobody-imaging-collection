"""Exact independent pairing audit by counting disjoint exceptional paths.

Run python -B verify_align.py --report alignment_audit.json
Only the Python standard library and the independent verify_scores.py are used.
No tables produced by the alignment code enter the counting argument.
"""
from argparse import ArgumentParser
from collections import Counter
from copy import deepcopy
from itertools import permutations, product
from pathlib import Path
import json
import sys

from verify_scores import (GROUPS, audit_group, forms, integer_rows, read, recompute,
                           require, scores)


ORDER = ['+++','---','-++','+-+','++-','+--','-+-','--+']
PATHS = tuple(product(range(3),repeat=7))
PERMS = tuple(permutations(range(3)))
PER_GROUP = 6**6
COMPLETIONS = 2**6


def same(value,want,label):
    # bools and floats are not valid encodings of integer counts.
    norm = lambda x: json.dumps(x,sort_keys=True,ensure_ascii=True)
    require(norm(value)==norm(want), 'mismatch at '+label)


def direct(rows,digits):
    """Rebuild a complete alignment, then score the eight raw sign patterns."""
    require(type(digits) is list and len(digits)==6 and
            all(type(i) is int and 0<=i<6 for i in digits),'invalid permutation choices')
    x,y,d = integer_rows(rows)
    pattern = [PERMS[0],PERMS[0]]+[PERMS[j] for j in digits]
    ys = [[row[i] for i in pi] for row,pi in zip(y,pattern)]
    ids = [sum(pi[j]*3**(6-i) for i,pi in enumerate(pattern[1:])) for j in range(3)]
    result = []
    templates = forms(x,3*d)
    for sign in ORDER:
        vector = [sum(v if s=='+' else -v for v,s in zip(row,sign)) for row in ys]
        result.append(scores(vector,3*d,templates)[0])
    return ids,result


def table(a,b,cut):
    return [[int(u+v>=cut) for v in b] for u in a]


def fixed_status(interval,threshold):
    lo,hi = interval
    require((lo>=threshold)==(hi>=threshold),'nonconstant comparison, cannot certify this law')
    return lo>=threshold


def marginals(g):
    """Every path starting with column j is possible for that column."""
    options = [[g['plus']],[g['minus']]]
    for sign in (0,1):
        for j in range(3):
            options.append([pair[sign] for path,pair in zip(PATHS,g['one']) if path[0]==j])
    intervals = [(min(v),max(v)) for v in options]
    all_one = [v[0] for v in g['one']]
    all_two = [v[1] for v in g['one']]
    broad = [(g['plus'],)*2,(g['minus'],)*2,
             (min(all_one),max(all_one)),(min(all_two),max(all_two))]
    return intervals,broad


def exceptional(g,side,limit):
    """Find exceptional paths and prove disjointness via a shared row label."""
    bad = [(path,score[side]) for path,score in zip(PATHS,g['one']) if score[side]<limit]
    require(bad,'empty exceptional set, this proof does not apply')
    shared = {}
    for row in range(7):
        col = {p[row] for p,v in bad}
        if len(col)==1:
            shared[str(row+1)] = next(iter(col))
    require(shared,'cannot establish disjointness by a common row')
    # For each canonical alignment, different columns must make different
    # choices in every row. Therefore no two of these paths can coexist.
    freq = Counter(v for p,v in bad)
    return dict(strict_limit=limit,bad_paths=len(bad),shared_entries=shared,
                bad_score_counts={str(k):v for k,v in sorted(freq.items())},
                worst=max(freq),bad_alignments=len(bad)*COMPLETIONS)


def law(records):
    A,B = (records[k] for k in GROUPS)
    cut = A['plus']+B['plus']
    specific,global_bounds = zip(*(marginals(records[k]) for k in GROUPS))
    left,right = global_bounds
    # Classes 0,1,2,3 denote +++, ---, one minus and two minuses.
    cls = [0,1,2,2,2,3,3,3]
    n = [1,1,3,3]
    paired = [fixed_status((left[i][0]+right[i][0],left[i][1]+right[i][1]),cut)
              for i in cls]
    fixed,never,variable = 0,0,0
    for i,(a,b) in enumerate(left):
        for j,(c,d) in enumerate(right):
            block = n[i]*n[j]
            if a+c>=cut:
                fixed += block
            elif b+d<cut:
                never += block
            else:
                require((i,j)==(2,3),'different exceptional block')
                variable += block
    require(variable==9 and fixed+never+variable==64,'unexpected comparison partition')
    bad1 = exceptional(A,0,cut-right[3][0])
    bad2 = exceptional(B,1,cut-left[2][0])
    require(bad1['worst']+bad2['worst']<cut,'exceptional pairs do not all fail')
    # The two exceptional events are disjoint unions of paths. Their Cartesian
    # product loses exactly one test. Every other pair loses none in this block.
    fewer = bad1['bad_alignments']*bad2['bad_alignments']
    maximum = fixed+variable
    hist = {str(maximum-1):fewer,str(maximum):PER_GROUP**2-fewer}
    require(0<fewer<PER_GROUP**2,'histogram has an empty endpoint')
    marginal_counts = []
    for g,rows in zip((A,B),specific):
        hits = sum(fixed_status(row,g['plus']) for row in rows)
        marginal_counts.append({str(hits):PER_GROUP})
    # Ancillary published counts condition on the first nonzero row's labels.
    # This partition is checked separately and is not used for the histogram.
    always,impossible,open_cells = 0,0,[]
    for i,(a,b) in enumerate(specific[0]):
        for j,(c,d) in enumerate(specific[1]):
            if a+c>=cut:
                always += 1
            elif b+d<cut:
                impossible += 1
            else:
                open_cells.append((i,j))
    ii = sorted(set(i for i,j in open_cells))
    jj = sorted(set(j for i,j in open_cells))
    require(set(open_cells)==set(product(ii,jj)),'unexpected auxiliary cell geometry')
    # After clipping automatic scores at their threshold, either no score is
    # exceptional, or exactly one is. Every exceptional score can occur.
    reduced = [1+len(q['bad_score_counts']) for q in (bad1,bad2)]
    return dict(cut=cut,paired_mask=paired,paired_histogram={str(sum(paired)):6*PER_GROUP**2},
                independent_histogram=hist,bad_paths=[bad1,bad2],always_by_class=fixed,
                impossible_by_class=never,variable_by_class=variable,
                marginal_counts=marginal_counts, extrema=specific,automatic=always,
                impossible=impossible,unresolved=[ii,jj],reduced=reduced)


def check_claims(source,claim,want):
    cut = want['cut']
    same(claim['cut'],cut,'combined threshold')
    same(claim['order'],ORDER,'sign ordering')
    raw = []
    for j,key in enumerate(GROUPS):
        _,v = direct(source[key],[0]*6)
        raw.append(v)
        same(claim[key]['as_is'],v,key+' original scores')
        for i,label in enumerate(('marginal_min','marginal_max')):
            same(claim[key][label],[q[i] for q in want['extrema'][j]],key+' '+label)
        same(claim[key]['counts'],want['marginal_counts'][j],key+' distribution')
    same(raw[0][0]+raw[1][0],cut,'direct original threshold')
    paired = claim['paired']
    mask = want['paired_mask']
    for k,v in dict(identical_pass_mask=mask,count=sum(mask),denominator=8,
                    canonical_pairs=6*PER_GROUP**2).items():
        same(paired[k],v,'paired '+k)
    ind = claim['independent']
    as_is = table(*raw,cut)
    same(ind['as_is'],as_is,'direct original independent table')
    hist = want['independent_histogram']
    for k,v in dict(counts=hist,denominator=64,n_pairs=PER_GROUP**2).items():
        same(ind[k],v,'independent '+k)
    for k in ('automatic','impossible','unresolved','reduced'):
        same(ind[k],want[k],'independent '+k)
    require(set(ind['examples'])==set(hist),'missing or unexpected extreme example')
    witness = {}
    for key,item in ind['examples'].items():
        alignment = item['alignment']
        require(type(alignment) is list and len(alignment)==2,'invalid example alignment')
        selected,values = [],[]
        for name,digits in zip(GROUPS,alignment):
            positions,v = direct(source[name],digits)
            selected.append(positions)
            values.append(v)
        cells = table(*values,cut)
        same(item['selections'],selected,key+' selection indices')
        same(item['scores'],values,key+' recomputed signed scores')
        same(item['table'],cells,key+' reconstructed 8 by 8 table')
        same(sum(map(sum,cells)),int(key),key+' observed count')
        # All six inter-group relabelings should preserve the paired mask.
        for pi in PERMS:
            indices = [0,1]+[i+2 for i in pi]+[i+5 for i in pi]
            same([bool(cells[i][j]) for i,j in enumerate(indices)],mask,key+' paired mask')
        witness[key] = dict(choices=alignment,selections=selected,total=sum(map(sum,cells)))
    return dict(original_independent=sum(map(sum,as_is)),examples=witness)


def controls(source,claim,want):
    """Alter one kind of submitted evidence at a time, leaving files intact."""
    first = str(min(map(int,want['independent_histogram'])))
    changes = [
        (('paired','count'),0),
        (('paired','canonical_pairs'),-1),
        (('independent','counts',first),0),
        (('independent','examples',first,'alignment',0,0),6),
        (('independent','examples',first,'selections',1,0),-1),
        (('independent','examples',first,'scores',1,3),-1),
        (('independent','examples',first,'table',1,1),0),
        (('independent','as_is',0,0),0),
    ]
    for path,replacement in changes:
        copy = deepcopy(claim)
        x = copy
        for part in path[:-1]:
            x = x[part]
        x[path[-1]] = replacement
        try:
            check_claims(source,copy,want)
        except ValueError:
            continue
        raise ValueError('negative control accepted at '+str(path))
    return len(changes)


def main():
    root = Path(__file__).resolve().parent
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('--data',type=Path,default=root/'source'/'published.json')
    cli.add_argument('--score',type=Path,default=root/'score.json')
    cli.add_argument('--aligned',type=Path,default=root/'aligned.json')
    cli.add_argument('--report',type=Path)
    cli.add_argument('--tamper-test',action='store_true')
    args = cli.parse_args()
    source = read(args.data)
    require(set(source)==set(GROUPS),'wrong source keys')
    records = {key:recompute(source[key]) for key in GROUPS}
    want = law(records)
    supplied = read(args.score)
    require(set(supplied)==set(GROUPS),'wrong score keys')
    audit = {key:audit_group(records[key],supplied[key]) for key in GROUPS}
    require(not any(v['mismatches'] for v in audit.values()),'submitted scores disagree')
    claim = read(args.aligned)
    examples = check_claims(source,claim,want)
    tests = controls(source,claim,want) if args.tamper_test else None
    if args.report:
        inputs = [args.data,args.score,args.aligned,Path(__file__),root/'verify_scores.py']
        require(args.report.resolve() not in {p.resolve() for p in inputs},'report overlaps input')
        result = dict(status='PASS',scores=audit,law=want,witnesses=examples,rejected_variants=tests)
        args.report.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print('PASS. Paired histogram:',want['paired_histogram'])
    print('Independent histogram:',want['independent_histogram'])
    print('Independent original count:',examples['original_independent'])
    if tests is not None:
        print('Rejected corruptions:',tests)


if __name__=='__main__':
    try:
        main()
    except (ValueError,TypeError,KeyError,IndexError,ArithmeticError,OSError) as exc:
        sys.exit(f'REJECT. {exc}')
