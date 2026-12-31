"""Boundary calculations. No patient linkage, no remote reads."""
from fractions import Fraction as F
from itertools import combinations,product
import source
from core import A,O,S,T,FDT,grade,u,margins,require,normal


def combined(a,o,miss=0,k=4):
    """Minimum lexicographic score over all membership assignments.
    miss MPR in the FDG-negative block, k non-MPR in FDG-positive."""
    require(0<=miss<=len(a) and 0<=k<=len(o),'Counts')
    # For each choice of negative MPRs, start with every non-MPR in
    # the negative block. Moving a non-MPR to the positive block has
    # an additive cost, so take the k smallest exact changes.
    h=len(a)-miss
    total=[u(a,[z]) for z in o]
    def best(ix):
        neg=[a[i] for i in ix]
        base=[h+u(neg,[z]) for z in o]
        delta=sorted(t+h-2*b for b,t in zip(base,total))
        return sum(base)+sum(delta[:k])
    return min(best(ix) for ix in combinations(range(len(a)),miss))


def group():
    bounds={}
    for key,move in [('tenths',None),('four',4),('six',6),('ten',10),('twelve',12)]:
        row=[]
        for delta in ([None] if move is None else [-move,move]):
            hist=source.levels(delta)
            a,b=[[i for i,nn in enumerate(hist) for _ in range(nn[j])] for j in (0,1)]
            row.append([u(a,b),u(a,b[-4:]),u(a,b[:10]),combined(a,b)])
        bounds[key]={'image_min':str(row[0][0]),'image_max':str(row[-1][0]),
                     'within_FDG_min':str(row[0][1]),'within_C_max':str(row[-1][2]),
                     'rule_min':str(row[0][3]),'gain_min':str(270-row[-1][2])}
    # Optional paired references using ordinal PD-L1 within the FDG blocks.
    b_sums=sorted(grade(v[0],v[1]) for v in margins())
    inner_grade=grade((2,13,12),(2,3,4))
    stress=[]
    for m,k in [(0,4),(0,3),(0,5),(1,4),(1,5),(2,4),(2,6)]:
        binary=F((27-m)*(14-k))+F((27-m)*k+m*(14-k),2)
        stress.append([m,k,str(binary),str(combined(A,O,m,k)),str(combined(A,O,m,k)-S)])
    fdg31=u(A,O[-4:])
    # Grid stress limited to the range of the surgical sample.
    return dict(readouts=bounds,binary_41='324',binary_50='999/2',within_31_tissue=list(map(str,b_sums)),
             binary_then_grade_41=[str(270+b_sums[0]),str(270+b_sums[-1])],
             binary_then_grade_50=str(378+inner_grade),
             within_36_grade=str(inner_grade),min_combined50=str(378+fdg31),
             secondary_false_negative_stress=stress,
             min_gains_delete_one_MPR=str(min(270-10-u(A[:i]+A[i+1:],O[:10]) for i in range(27))),
             min_gains_delete_one_non_MPR=str(27*9-u(A,O[:9])),
             min_within_CT_positive=str(u(A[:23],O[-4:])),
             binary_CT_41=str(F(23*10)+F(23*4+4*10,2)),
             binary_CT_50=str(F(23*14)+F(23*9+4*14,2)),
             lex50_minus_binary_min=str(fdg31-F(27*9,2)),
             lex50_minus_binary_max=str(F(27*9,2)))


def certificates(points,number=9):
    """Least possible *total* score for number unknown values to touch
    (not necessarily strictly exceed) at least k observed values in all.
    Costs are in hundredths of SUV. Values must be nonnegative."""
    costs=[0]+sorted(points)
    dp=[0]
    for _ in range(number):
        prev=dp
        dp=[min(prev[t-k]+costs[k] for k in range(max(0,t+1-len(prev)),min(t,len(points))+1))
            for t in range(len(prev)+len(points))]
    return dp


def mean_proof():
    # If these are rounded means the total of all 50 is < 158.50.
    limit=36*345+14*245
    rows=[]
    for e in range(0,13):
        lower=[i-e for i in A]
        known=sum(A+O)-41*e
        dp=certificates(lower)
        budget=limit-known
        lost=max(k for k,v in enumerate(dp) if v<budget)
        slope=max(F(100*(j+1),x) for j,x in enumerate(sorted(lower)))
        rows.append(dict(error_hundredths=e,known_sum_min=known,
                         missing_sum_upper_open=budget,extra_min=243-lost,
                         delta_min=str((331+243-lost-T)/621),
                         max_slope=str(slope),linear_extra_min=str(243-slope*budget/100),
                         cost_for_184=dp[184],cost_for_185=dp[185],
                         safe_missing_mean_open=str(F(dp[184],900)),
                         safe_total_mean_open=str(F(known+dp[184],5000))))
    # Boundary witness. The two class histograms shift downward together.
    # Move one non-MPR bar in the top mixed tie up by one thousandth.
    a=[10*x-50 for x in A]
    o=[10*x-50 for x in O]
    o[-1]+=1
    missing=[1]+[3951]*8
    require(u(a,o)==331 and u(a,missing)==59,'Mean-threshold limit')
    require(u(a,o+missing)<T,'Reversal')
    return dict(rows=rows,threshold_example=dict(known_U='331',extra_U='59',
        missing_sum_milli=sum(missing),all_sum_milli=sum(a+o+missing)))


def envelope(a,b,c,d,grid):
    # Keeping four FDG-negative unseen values variable, maximise the FDG
    # score at each extra MPR score. b = surgical FDG+, c = surgical FDG-.
    r=a+b+d
    entries={(u(a,[x]),u(r,[x])) for x in grid}
    dp={u(a,d):u(r,c)}
    for j in range(4):
        old=dp
        dp={}
        for x,y in entries:
            for cost,val in old.items():
                key=cost+x
                dp[key]=max(dp.get(key,-1),val+y)
    return dp


def relation():
    # With no maximum on unobserved readings D can be placed higher
    # than every other score. An E above all known values still lies below D.
    ordinal=sorted(set(A+O))
    grid=[0]+ordinal+[(a+b)//2 for a,b in zip(ordinal,ordinal[1:])]+[600]
    cases={'free':([610]*5,grid),'tenths_in_observed_range':([590]*5,range(180,591,10)),
           'tenths_response_median':([340,340,590,590,590],range(180,591,10))}
    report={}
    for label,(d,values) in cases.items():
        table=envelope(A,O[-4:],O[:-4],d,values)
        worst=max(v for k,v in table.items() if k<=T-S)
        report[label]=dict(max_F_for_nonpositive=str(worst),
             max_F=str(max(table.values())),min_extra_given_U403=str(min(k for k,v in table.items() if v>=403)),
             min_extra_given_U405=str(min(k for k,v in table.items() if v>=405)))
    # Minimum at the opposite endpoint: four lowest orange values in FDG+,
    # unseen FDG+ below everything, unseen FDG- above everything.
    report['min_F']=str(u(A+O[:4],O[4:]))
    report['max_F']=str(max(F(v['max_F']) for v in report.values() if isinstance(v,dict)))
    report['fixed_bar_rank_test']=dict(
        p_lower_U402_5=normal(F(805,2),2892,cc=False),
        p_lower_U403=normal(403,2892,cc=False),
        min_rank_score_two_sided_normal='403')
    return report
