"""Synthetic proof of ambiguity. Units 0.001 SUV. No patient records."""
from statistics import median
from collections import Counter
from fractions import Fraction as F
from core import (A,O,S,synthetic,margins,check_ct,u,require,normal,
                  penalty,exact,tissue_p)


def common():
    a,b,c,_,_=synthetic(True)
    # Each slot represents an artificial value, not a person in the source.
    v=[10*t for t in a[:10]+a[19:]+b[:2]+c+[241,242,401,410]]
    v+=[3370]*5+[3380]+list(range(3478,3483))+list(range(3698,3703))
    g=list(map(int,'201111111122222222'+'02'+'0001111222'+'0011'+'111111'+'02102'+'22122'))
    fd=[1]*20+[0]*14+[1]*16
    ct=[0]*4+[1]*14+[0]*2+[0]*8+[1]*2+[0]*4+[1]*16
    require(len(v)==len(g)==len(fd)==len(ct)==50,'Length')
    return list(zip(v,fd,ct,g))


def assignment(above):
    # Only two five-slot blocks differ, no mixed surgical ties are split.
    fixed='A'*18+'BB'+'C'*10+'EEEE'+'AAABBD'
    return fixed+('DDAAA'*2 if above else 'AAADD'*2)


def scenario(above,rows):
    labels=assignment(above)
    require(len(labels)==50,'All slots')
    blocks=[[row for row,k in zip(rows,labels) if k==g] for g in 'ABCDE']
    require([len(t) for t in blocks]==[27,4,10,5,4],'Five blocks')
    require(all(r[1]==int(k in 'ABD') for r,k in zip(rows,labels)),'FDG per cell')
    require(check_ct([sum(r[2] for r in z) for z in blocks]),'CT margins')
    grades=tuple(tuple(sum(r[3]==i for r in z) for i in range(3)) for z in blocks)
    require(grades in margins(),'Grade margins')
    a,b,c,d,e=([r[0] for r in z] for z in blocks)
    def bins(values):return sorted(10*((x+50)//100) for x in values)
    require(bins(a)==A and bins(b+c)==O,'Both plotted histograms')
    require(u(a,b+c)==S and u(a,b)==69,'Surgical scores')
    cmp=lambda x,y:(x>y)-(x<y)
    require([cmp(x,y) for x in sorted(a) for y in sorted(b+c)]==
            [cmp(x,y) for x in A for y in O],'All surgical comparisons')
    plus=[r[:2][::-1] for r,k in zip(rows,labels) if k=='A']
    minus=[r[:2][::-1] for r,k in zip(rows,labels) if k!='A']
    rule=u(plus,minus)
    require(rule==378+u(a,b+d),'Direct and decomposed comparison')
    require(rule==(511 if above else 499),'Combination reversal')
    by_grade=(u([(r[1],r[3]) for r,k in zip(rows,labels) if k=='A'],
                [(r[1],r[3]) for r,k in zip(rows,labels) if k!='A']))
    require(by_grade==F(1019,2),'Grade comparator')
    return dict(B_score=str(u(a,b)),D_score=str(u(a,d)),E_score=str(u(a,e)),
        image_only=str(u(a,b+c+d+e)),joint=str(rule),joint_auc=str(rule/621),
        binary_fdg='999/2',fdg_then_grade=str(by_grade),
        vs_fdg=str((rule-F(999,2))/621),vs_fdg_grade=str((rule-by_grade)/621))


def fixed_distribution():
    rows=common()
    v,fd,ct,grade=map(list,zip(*rows))
    require(Counter(zip(fd,ct))=={(0,0):12,(0,1):2,(1,0):6,(1,1):30},'FDG vs CT')
    r=[x for x,y in zip(v,fd) if y]
    n=[x for x,y in zip(v,fd) if not y]
    p=[x for x,y in zip(v,grade) if y==2]
    q=[x for x,y in zip(v,grade) if y!=2]
    ts=tissue_p(v,grade)
    ts['exact_high_p']=float(exact(p,q))
    require(all(.0005<ts[k]<.0015 for k in ['kw_p','high_p_cc','high_p','exact_high_p']),'Tissue')
    med=[median(g)/1000 for g in (r,n)]
    require(med==[3.429,2.365],'Response medians')
    rank=u(r,n)
    xp=exact(r,n)
    pc=normal(rank,penalty(v))
    require(max(float(xp),pc)<.001,'FDG rank checks')
    return dict(above=scenario(True,rows),below=scenario(False,rows),
        same_joint_distribution=True,fdg_medians=med,fdg_U=str(rank),
        fdg_p_cc=pc,fdg_p_exact=str(xp),tissue=ts)
