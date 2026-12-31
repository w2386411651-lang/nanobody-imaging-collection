"""Artificial counterexamples only. No linked clinical observations."""
from statistics import median
from fractions import Fraction as F
from collections import Counter
from itertools import product
from core import (synthetic,tissue_p,check_ct,margins,penalty,normal,u,exact,require,
                  doubled_ranks,T,A,O,S)


def record(pair,positive):
    # Units of 0.001 SUV. These are explicitly constructed scenarios.
    a,b,c,d,e=([10*x for x in g] for g in synthetic(positive))
    if pair=='moments':
        sign=-1 if positive else 1
        d=[3370,4300+2*sign,4400,5000-9*sign,5200+7*sign]
        labels=['001111112111112222222221122','0222','0001111112','01211','0022']
    else:
        labels=['001111112111112222222221122','0222','0001111112',
                '01121' if positive else '01112','0022']
    require(all(abs(10*i-j)<50 for i,j in zip(A+O,a+c+b)),'Score precision')
    require(u(a,b+c)==S,'Surgical AUC')
    require(min(a+b+c)<=min(d+e)<=max(d+e)<=max(a+b+c),'Within plotted range')
    require(tuple(tuple(text.count(str(j)) for j in range(3)) for text in labels) in margins(),
            'Grade cells')
    require(check_ct((23,3,1,4,1)),'CT compatibility')
    # One valid synthetic assignment for the two ancillary category labels.
    ct=[0]*4+[1]*23+[0]+[1]*3+[0]*9+[1]+[0]+[1]*4+[1]+[0]*3
    fd=[1]*31+[0]*10+[1]*5+[0]*4
    tissue=list(map(int,''.join(labels)))
    v=a+b+c+d+e
    require(len(v)==len(ct)==len(fd)==len(tissue)==50,'Synthetic totals')
    require(Counter(zip(fd,ct))=={(0,0):12,(0,1):2,(1,0):6,(1,1):30},'CT vs FDG')
    require(sum(ct[:27])==23 and sum(ct[27:41])==4,'CT vs MPR')
    r=a+b+d
    n=c+e
    ufd=u(r,n)
    tissue_results=tissue_p(v,tissue)
    t1=[x for x,g in zip(v,tissue) if g==2]
    t0=[x for x,g in zip(v,tissue) if g!=2]
    tissue_results['exact_high_p']=float(exact(t1,t0))
    require(all(.0005<q<.0015 for k,q in tissue_results.items()
                if k in ['high_p_cc','high_p','kw_p','exact_high_p']),'Tissue rank checks')
    t=penalty(v)
    xp=exact(r,n)
    meds=[median(g)/1000 for g in (r,n)]
    require(meds==[3.425,2.365],'FDG medians')
    require(max(xp,normal(ufd,t),normal(ufd,t,cc=False))<.001,'FDG rank checks')
    extra=u(a,d+e)
    require((S+extra>T)==positive,'Composite sign')
    profiles={}
    groups=[('all',[0]*50),('fdg',fd),('ct',ct),('grade',tissue),
            ('stratum',[0]*27+[1]*4+[2]*10+[3]*5+[4]*4),
            ('surgery',[0]*41+[1]*9),('full_endpoint',[1]*27+[0]*23)]
    for label,ids in groups:
        for i in set(ids):
            values=[x for x,g in zip(v,ids) if g==i]
            profiles[label,i]=tuple([sum(values),sum(x*x for x in values),median(values)])
    rank_profile=sorted(zip(doubled_ranks(v),fd,ct,tissue))
    rounded=tuple((x+50)//100 for x in v)
    result=dict(extra=str(extra),total=str(S+extra),grade_delta=str((S+extra-T)/621),
                fdg_U=str(ufd),fdg_medians=meds,fdg_p_exact=str(xp),
                fdg_p_cc=normal(ufd,t),fdg_p=normal(ufd,t,cc=False),
                tissue=tissue_results,unoperated_mean=str(F(sum(d+e),9000)),
                tissue_medians=[median([x for x,g in zip(v,tissue) if g==i])/1000 for i in range(3)])
    return result,profiles,rank_profile,rounded


def audit():
    out={}
    for key in ('wide','moments'):
        x,xmom,xseq,xrnd=record(key,True)
        y,ymom,yseq,yrnd=record(key,False)
        require(xseq==yseq,'Different grade, FDG or CT ranks')
        for k in ('fdg_U','fdg_medians','fdg_p_exact','fdg_p','fdg_p_cc','tissue','tissue_medians'):
            require(x[k]==y[k],'Mismatched summary: '+k)
        if key=='moments':
            require(xmom==ymom and xrnd==yrnd,'Different moments or rounded scores')
        out[key]=dict(above=x,below=y,same_moments=xmom==ymom,same_tenths=xrnd==yrnd)
    return out
