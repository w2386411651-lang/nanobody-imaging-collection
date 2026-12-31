"""Independent check of APN09 ordering under whole-cohort FDG summaries.
Only aggregate inputs, mathematical constructions and aggregate outputs.
No network or file writes. Units in the construction are tenths of SUV.
Run: python -B independent.py path/to/Zhou2025.pdf
"""
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
from math import sqrt,erfc,comb
import hashlib,sys,json
import numpy as np
from pypdf import PdfReader

def need(ok):
    if not ok:raise ValueError("Independent check failed")

file=Path(sys.argv[1]) if len(sys.argv)>1 else Path("inputs/Zhou2025.pdf")
need(hashlib.sha256(file.read_bytes()).hexdigest()=="514bf4088ba7cc8c32fb52753e0f3a1dd3d5951c9e977bd177e3401204ed64c6")
pdf=PdfReader(file)
table=" ".join(pdf.pages[0].extract_text().split())
for text in ("Non-MPR 4 6 4 14 MPR 2 13 12 27", "Non-response 5 6 3 14 Response 4 16 16 36", 
             "10 0 10 Response 4 27 31","10 4 14 Response 4 23 27","12 2 14 Response 6 30 36"):
    need(text in table)
data=np.array(pdf.pages[3].images[0].image.convert("RGB"),dtype=int)
r,g,b=np.moveaxis(data,-1,0)
def profile(isblue):
    mask=((b-r>86)&(g<140)) if isblue else ((r-b>100)&(g<150))
    colors=mask[635:699].mean(0)>.99
    col=np.where(colors)[0]
    chunks=np.split(col,np.flatnonzero(np.diff(col)>1)+1)
    levels=[]
    for c in chunks:
        assert len(c)>=5
        y=100+np.flatnonzero(mask[100:700,c].mean(1)>.5)[0]
        levels.append(round((735-y)/10.3))
    return levels
M=profile(True)
A=profile(False)
def U(x,y):
 return Q(sum(2*(a>b)+(a==b) for a in x for b in y),2)
def med(x):
 z=sorted(x)
 assert len(z)%2==0
 return Q(z[len(z)//2-1]+z[len(z)//2],2)

def subtract(x,y):
    out=list(x)
    for v in y:out.remove(v)
    return out

need(len(M)==27 and len(A)==14 and U(M,A)==Q(665,2))
grade=U([0]*2+[1]*13+[2]*12,[0]*7+[1]*9+[2]*7)
need(grade==Q(781,2))

# Feasible 3-grade breakdown and CT counts, one mathematical possibility.
# Strata: surgery MPR, surgery non-MPR FDG+, surgery non-MPR FDG-,
#         no surgery FDG+, no surgery FDG-.
def compatibility():
    cells=[(2,13,12),(1,1,2),(3,5,2),(1,2,2),(2,1,1)]
    def total(*ix):
        return tuple(map(sum,zip(*(cells[i] for i in ix))))
    need(total(0)==(2,13,12) and total(1,2)==(4,6,4))
    need(total(0,1,3)==(4,16,16) and total(2,4)==(5,6,3))
    ct=[23,3,1,4,1]
    need(ct[0]==23 and ct[1]+ct[2]==4)
    need(ct[0]+ct[1]+ct[3]==30 and ct[2]+ct[4]==2)
    need(all(0<=j<=sum(c) for j,c in zip(ct,cells)))
    return True

def exact(r,n):
    # Conditional two-sided permutation probability defined by |U-EU|.
    # Choose the 14 nonresponders. Double ranks avoid half units.
    sizes=Counter(r+n)
    k=len(n)
    dp=[Counter() for _ in range(k+1)]
    dp[0][0]=1
    used=0
    for _,width in sorted(sizes.items()):
        rank2=2*used+width+1
        for j in reversed(range(k)):
            for z in range(1,min(width,k-j)+1):
                for s,count in dp[j].items():
                    dp[j+z][s+rank2*z]+=count*comb(width,z)
        used+=width
    need(sum(dp[k].values())==comb(50,k))
    obs=abs(2*U(r,n)-504)
    return Q(sum(t for s,t in dp[k].items() if abs(s-51*k)>=obs),comb(50,k))

def normal(u,q,cc):
    return erfc((abs(float(u)-252)-cc)/sqrt(2*42*(51-q/2450)))

def witness(label,ar,u,v,shift=None):
    # ar is a synthetic 4-count allocation, u,v are synthetic blocks.
    # shift acts on all tied bars at the specified score. It is never
    # asserted that an unmeasured score equals a constructed value.
    need(len(ar)==4 and len(u)==5 and len(v)==4)
    def perturb(g):
        return [s+(shift or {}).get(s,0) for s in g]
    m=perturb(M)
    a=perturb(A)
    r=m+perturb(ar)+perturb(u)
    n=perturb(subtract(A,ar))+perturb(v)
    need(U(m,a)==U(M,A))
    T=sum(t**3-t for t in Counter(r+n).values())
    ufdg=U(r,n)
    x=U(m,perturb(u+v))
    tail=float(exact(r,n))
    normal_cc=normal(ufdg,T,.5)
    need(max(tail,normal_cc)<.001)
    return dict(name=label,median=[float(med(y)/10) for y in (r,n)],
        mean=[float(sum(y)/len(y)/10) for y in (r,n)],
        FDG_U=float(ufdg),extra_U=float(x),delta_vs_three_grade=float((U(m,a)+x-grade)/621),
        normal_two_sided_cc=normal_cc,normal_two_sided=normal(ufdg,T,0),
        exact_abs_two_sided=tail)

def bound():
    # R and N are the groups of 36 and 14 by FDG response.
    # Within surgery, choose 4 orange FDG+ arbitrarily. Upper bound
    # on the rank contributions of the 31 surgical FDG+ vs the 10 FDG-.
    candidates=[]
    for i in combinations(range(14),4):
        ar=[A[j] for j in i]
        an=subtract(A,ar)
        candidates.append((U(M+ar,an),max(an[6:8]) if an else 0,med(an+[100]*4)))
    a=max(t[0] for t in candidates)
    b=max(t[0] for t in candidates if t[2]>=24)
    need(a==Q(607,2) and b==294)
    # If FDG+ median is 34 exactly, at least 2 of 5 added FDG+
    # are <=34, because M already includes 14 scores >34 and 17 >=34.
    # Else 18th >=34 and 19th >34. Thus extra positive cost >=31.
    need(sum(t>34 for t in M)==14 and sum(t>=34 for t in M)==17)
    need(U(M,[34,34])==31 and max(A)==34)
    # With extra U<=58, 4 added FDG- can contribute at most 27 vs M,
    # so at most one is <=34. The other three each lose to at most
    # three of the nine people in (ar + u). Thus U(ar+u,v)<=18.
    # Exact 24 median in FDG- is not required for the first inequality.
    exact_R_ub=a+50+27+18
    exact_both_ub=b+50+27+18
    # If R median <34.5, two added R must be <35. Each costs >=14,
    # so V costs <=30. At most 2 V can be <35. With <=1, cross
    # contribution <=18. With 2, each must be >=34 (a V <34 costs
    # >=17, so two would cost >=31). At most one V equals 34.
    # Its gain vs ar is at most 1 as only two orange bars equal 34.
    # Thus cross gain <=3*4+2*2+1=17 in this case.
    need(A.count(34)==2)
    rounded_R_ub=a+50+30+18
    # Tie penalty is convex and maximised by putting all 9 added
    # scores at the largest existing tied group.
    h=Counter(M+A)
    q=sum(i**3-i for i in h.values())
    z=max(h.values())
    Qmax=q+(z+9)**3-z**3-9
    need(Qmax==2892)
    # All conditional scenarios assume the observed FDG+ rank-sum
    # direction is higher, and the test is a two-sided normal test.
    need(normal(rounded_R_ub,Qmax,0)>.001)
    # For exact and rounded means use sum over all 50. Every new
    # nonnegative y incurs <=23/40*y lost points against M. For an
    # arbitrarily fine grid the maximum slope occurs just above a bar.
    slope=max(Q(sum(t<=v for t in M),v) for v in M)
    need(slope==Q(23,40))
    upper=36*34+14*24-sum(M+A)
    # Even if all 41 observed values differ by +/-0.05 SUV, the
    # slope is at most 46/79 per tenth. An original 0.1 gap can close
    # to a tie, so use the printed AUC constraint for the whole claim.
    fine_slope=max(Q(2*sum(t<=v for t in M),2*v-1) for v in M)
    fine_X=243-fine_slope*(upper+25+Q(41,2))
    need(fine_slope==Q(46,79) and fine_X==Q(5328,79))
    return dict(fixed_surgical_rank_max=str(a),fixed_surgical_rank_max_for_exact_N_median=str(b),
        max_tie_penalty=Qmax,conditional_max_FDG_U_if_X_le_58=[
        [label,str(v),normal(v,Qmax,0)] for label,v in
        [('exact_both',exact_both_ub),('exact_R_only',exact_R_ub),('rounded_R_below_3.45',rounded_R_ub)]],
        mean_lower_X_exact=str(243-slope*upper),
        mean_lower_X_rounded=str(243-slope*(upper+25)),
        mean_lower_X_rounded_all_41_half_step=str(fine_X),
        mean_rounded_with_printed_AUC_lower_delta=str((331+fine_X-grade)/621))

if __name__=="__main__":
    out=dict(margins_compatible=compatibility(),bounds=bound(),witnesses=[
       witness('exact medians/grid, positive',[24,32,34,34],[34,34,35,36,37],[26]*4),
       witness('ties-to-even, negative',[24,32,34,34],[34]+[59]*4,[31,31,58,58]),
       witness('0.001 perturbation, ordinary rounding, negative',[24,32,34,34],
                 [34]+[59]*4,[31,31,58,58],{34:Q(-1,100)}),
       witness('boundary perturbation 0.05, both medians exact, negative',[24,32,34,34],
                 [34]+[59]*4,[31,31,58,58],{34:Q(-1,2),35:Q(-1,2)}),
       witness('exact means, R median exact, N median rounds up',A[-4:],[28,28,29,29,29],[28,28,28,29]),
       witness('ordinary rounding, larger reversal',A[-4:],[34]+[59]*4,[33,33,58,58],
                 {23:Q(1,100),24:Q(1,100),34:Q(-1,100)})])
    print(json.dumps(out,indent=2))
