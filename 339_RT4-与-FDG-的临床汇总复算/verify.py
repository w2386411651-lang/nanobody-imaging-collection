"""Check the distances, colors and direction inequalities using exact arithmetic."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import sqrt, ceil

def check_points(rgb, coords, r, e, strict, kind):
    ends=[-e,e]
    items=[]
    for x,y in coords:
        assert 128<=x<758 and 910<=y<1352
        red,gr,bl=map(int,rgb[y,x])
        if strict:
            assert (red,gr,bl)==(37,49,95)
        else:
            assert red<=55 and gr<=67 and bl<=120 and bl>=red+45 and bl>=gr+32 and gr>red
        fx=[2+Q(8*(x+u-123-a),610+b-a) for u,a,b in product((-r,r),ends,ends)]
        ty=[Q(30*(2709+2*a-2*(y+v)),455+a-b) for v,a,b in product((-r,r),ends,ends)]
        lm,hm,lo,hi=min(fx),max(fx),max(Q(0),min(ty)),max(ty)
        if kind=='higher':
            assert lo>hm
        if kind=='double':
            assert lo>2*hm
        if kind=='lower':
            assert hi<lm
        items.append((lm,hm,lo,hi))
    assert all((x-X)**2+(y-Y)**2>4*r*r for (x,y),(X,Y) in combinations(coords,2))
    return items

def confirm(rgb,cert,r,e,strict):
    assert set(cert)=={'any','sum','excess','higher','double','lower'}
    loc={k:check_points(rgb,v,r,e,strict,k) for k,v in cert.items()}
    sizes={k:len(v) for k,v in cert.items() if k not in ('sum','excess')}
    assert all(v<=118 for v in sizes.values())
    # Simple necessary tests for the hypothesis that x belongs to the
    # 118 FDG observations. Passing them does not verify the hypothesis.
    ss=[]
    for points in loc.values():
        need=sum(max(Q(0),f-Q('4.755'),Q('4.745')-g)**2 for f,g,_,_ in points)
        ss.append(float(need))
        assert need<=118*Q('1.435')**2
        assert sum(f for f,g,t,u in points)<=118*Q('4.755')
    # Work on a single jointly separated family for all sum calculations.
    vals=sorted(t for f,g,t,u in loc['sum'])
    S=sum(vals)
    # Bone maximum via between-group SS, allowing population or sample SD.
    bone_upper=7.835+4.325*sqrt(172/77)
    rawbone=sum(vals[:max(len(vals)-41,0)])
    bone_min=max(float(rawbone/77),7.825-4.325*sqrt(172/77))
    node_min=max(float(sum(vals[:max(len(vals)-77,0)])/41),
                 (float(S)-77*bone_upper)/41,21.575-13.125*sqrt(68/41))
    # Post hoc strengthening via a quadratic bound on the sum of the
    # lower endpoints that can belong to the 77 shared bone lesions.
    assert len(vals)<=118
    padded=vals+[Q(0)]*(118-len(vals))
    V=249*((Q('7.835')-5)**2+Q('4.325')**2)
    w=sorted(t-max(Q(0),t-5)**2/20 for t in padded)
    enhanced=(S-sum(w[-77:])-V/20)/41
    robustness={}
    for label,cut in [('above_FDG',Q('4.755')),('above_all_RT4',Q('12.025'))]:
        # Delete the m highest lower bounds if up to m dot identities fail.
        robustness[label]=max([-1]+[m for m in range(len(vals)+1)
                                    if sum(vals[:len(vals)-m])>118*cut])
    return dict(radius=r,error=e,strict=strict,counts=sizes,
                max_required_FDG_ss=max(ss),n_for_sum=len(vals),suv_sum=float(S),
                common_mean_min=float(S/118),pair_gap_min=float(S/118-Q('4.755')),
                sites_lower=[node_min,bone_min],bone_mean_max=bone_upper,
                node_lower_quadratic=float(enhanced),
                unique_mean_max=float((358*Q('12.025')-S)/240),
                common_minus_unique_min=float(S/118-(358*Q('12.025')-S)/240),
                identity_failures_tolerated=robustness,
                higher_min_by_site=[max(0,sizes['higher']-77),max(0,sizes['higher']-41)])

def only(table):
    out={}
    for label,k in [('SUV',1),('TBR',3)]:
        rows=[]
        for rt,fdg in zip(table['RT4'][:2],table['FDG'][:2]):
            n,f=rt[0],fdg[0]
            mu,s,cut=[Q(str(x))+Q(sign,200) for x,sign in
                      ((rt[k],-1),(rt[k+1],1),(fdg[k],1))]
            # Minimal number of ALL observations strictly above cut.
            above=ceil(n*(mu-cut)**2/((mu-cut)**2+s*s))
            assert mu>cut
            rows.append(dict(n=n-f,mu_min=float(mu)-float(s)*sqrt(f/(n-f)),
                             compare_max=float(cut),count_min=max(0,above-f)))
        out[label]=dict(sites=rows,mu_min=sum(z['n']*z['mu_min'] for z in rows)/240,
                        count_min=sum(z['count_min'] for z in rows))
    return out

def ranks(table):
    """Sharp one-margin order bounds, conservative across the two margins."""
    out={}
    for label,k in [('SUV',1),('TBR',3)]:
        rows=[]
        for rt,fdg in zip(table['RT4'][:2],table['FDG'][:2]):
            n,f=rt[0],fdg[0]
            mu,s=rt[k]-.005,rt[k+1]+.005
            mf,sf=fdg[k]+.005,fdg[k+1]+.005
            curve=[]
            for beat in range(1,f+1):
                top=f-beat+1
                ceil_fdg=mf+sf*sqrt((beat-1)/top)
                gap=max(0,mu-ceil_fdg)
                # Verify independently in test_rt4.py using exact inequalities.
                count=max(0,ceil(n*gap**2/(gap**2+s**2))-f)
                curve.append([beat,count,ceil_fdg])
            rows.append(curve)
        out[label]=rows
    return out
