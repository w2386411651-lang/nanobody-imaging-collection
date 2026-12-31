"""Clinical summaries and region-vote comparisons, no patient crosswalks."""
from collections import Counter
from itertools import product,combinations
from math import comb
from fractions import Fraction as Q
from source import require,PET

SITES='Skull Rib Sternum Scapula Spine Humerus Femur Pelvis EMD'.split()
FINE='Skull Rib Sternum Scapula Spine Humeral_head Humeral_body Femoral_head Femoral_body Pelvis EMD'.split()
CYCLE='Diagnosis Skull Rib Sternum Scapula Spine Humeral_head Humeral_body Humerus Femoral_head Femoral_body Femur Pelvis EMD'.split()

def difference(p,f,n=40):
    return [sum(sorted(p)[:n])-sum(sorted(f)[-n:]),sum(sorted(p)[-n:])-sum(sorted(f)[:n])]

def stats(v):
    n=len(v);z=sum(v)
    d=sum(0<y<3 for y in v)
    # of three reader pairs, exactly two disagree on a split row
    k=1-Q(3*n*d,z*(3*n-z)) if z not in (0,3*n) else None
    return dict(n=n,split=d,majority=sum(y>=2 for y in v),kappa=round(float(k),9) if k!=None else None,
        positive_agreement=str(Q(z-d,z))if z else None,
        negative_agreement=str(Q(3*n-z-d,3*n-z))if z!=3*n else None)

def blocks(rows):
    data={key:[] for key in PET}
    v=rows['7B']
    for i in range(0,len(v),14):
        block=v[i:i+14]
        require([t[0] for t in block]==CYCLE and len(set(t[-1] for t in block))==1,'Layout')
        pet=block[0][-1].split()[0]
        require(all(t in ('yes','no') for z in block for t in z[1:4]),'Readers')
        d={s:tuple(int(q=='yes') for q in (a,b,c)) for s,a,b,c,_ in block}
        for key,prefix in [('Femur','Femoral'),('Humerus','Humeral')]:
            require(d[key]==tuple(map(max,d[prefix+'_head'],d[prefix+'_body'])),'Head/body union')
        data[pet].append(d)
    require([len(v) for v in data.values()]==[53,41],'Study counts')
    return list(data.values())

def is_split(t):return int(0<sum(t)<3)

def max_match(x,y,ok):
    # Maximum cardinality matching: edges have no clinical interpretation.
    owner={}
    def augment(i,seen):
        for j,b in enumerate(y):
            if j not in seen and ok(x[i],b):
                seen.add(j)
                if j not in owner or augment(owner[j],seen):
                    owner[j]=i
                    return True
        return False
    return sum(augment(i,set())for i in range(len(x)))

def matched_summary(xx,n=40):
    p,f=xx
    return dict(total=[sum(x) for x in xx],
            histogram=[dict(sorted(Counter(x).items()))for x in xx],
            gap40=difference(p,f,n),
            fewer_per_block=[max(0,n-max_match(p,f,lambda a,b:a>=b)),
                             min(n,max_match(p,f,lambda a,b:a<b))],
            more_per_block=[max(0,n-max_match(p,f,lambda a,b:a<=b)),
                             min(n,max_match(p,f,lambda a,b:a>b))])

def clinical(rows):
    # Diagnostic accuracy. Majority-positive counts come from Fig. 7B sheet.
    # Select total-compatible tables via exact rounding; a second script
    # independently inverts rates and all printed confidence endpoints.
    def tab(n,pos,rates):
        fits=[]
        for tp,tn in product(range(pos+1),range(n-pos+1)):
            fp=pos-tp;fn=n-pos-tn
            frac=[(tp,tp+fn),(tn,tn+fp),(tp,pos),(tn,n-pos)]
            if all(y and (2000*x+y)//(2*y)==r for (x,y),r in zip(frac,rates)):
                fits.append((tp,fn,tn,fp))
        require(len(fits)==1,'Diagnostic margins')
        return fits[0]
    m=[sum(s=='Diagnosis' and kind.startswith(pet) and (a,b,c).count('yes')>=2
           for s,a,b,c,kind in rows['7B']) for pet in PET]
    p,f=tab(53,m[0],[969,714,838,938]),tab(41,m[1],[846,600,786,692])
    dx=set()
    def retain(v):
        for t in product(*(range(i+1) for i in v)):
            if sum(t)==40:yield t
    for a,b in product(retain(p),retain(f)):
        n=a[0]+a[1]
        if n!=b[0]+b[1]:continue
        for pos_err in range(max(0,a[1]+b[1]-n),min(a[1],b[1])+1):
            for neg_err in range(max(0,a[3]+b[3]-40+n),min(a[3],b[3])+1):
                joint=pos_err+neg_err
                win=b[1]+b[3]-joint;loss=a[1]+a[3]-joint
                t=win+loss
                pr=min(Q(1),Q(sum(comb(t,i) for i in range(min(win,loss)+1))*2,2**t))
                dx.add((n,win-loss,Q(a[0]-b[0],n),Q(a[2]-b[2],40-n),win,loss,pr))
    keys='ref_positive correct sensitivity specificity pfbc_only_correct fdg_only_correct mcnemar_twosided'.split()
    rng=lambda seq:[min(seq),max(seq)]
    resp=[]
    for s,pos in [('5D','CR'),('5E','CMR')]:
        cells=Counter((x=='sCR, CR',y==pos) for x,y in rows[s])
        resp.append([cells[t] for t in [(1,1),(1,0),(0,0),(0,1)]])
    require(resp==[[11,6,8,0],[4,6,3,2]],'Response')
    return dict(ordered_as='TP,FN,TN,FP',diagnostic=[p,f],response=resp,
        decisions=dict(total=len(rows['5C']),changed=sum(x!=y for x,y in rows['5C'])),
        nested_response_gain=[max(0,10-6)+5-7,min(10,11)+5-7],
        subsets={key:rng(val)for key,val in zip(keys,zip(*dx))})

def study(rows):
    pair=blocks(rows)
    result={}
    for area in CYCLE:
        vectors=[[t[area]for t in grp]for grp in pair]
        details=[stats(list(map(sum,v)))for v in vectors]
        differences=[sum(x[i]!=x[j] for x in v)for v in vectors for i,j in combinations(range(3),2)]
        result[area]=dict(raw=details,pairwise_12_13_23=[differences[:3],differences[3:]],
                 gap40=difference(*[list(map(is_split,v))for v in vectors]))
    for area,k,_,_,_,pet in rows['7C']:
        require(abs(result[area]['raw'][PET.index(pet.split()[0])]['kappa']-float(k))<1e-8,'Kappa')
    def summarize(score):
        return matched_summary([[score(t)for t in z]for z in pair])
    bones={}
    for name,stem in [('Femur','Femoral'),('Humerus','Humeral')]:
        def masks(t):
            a,b,w=t[stem+'_head'],t[stem+'_body'],t[name]
            return [int(is_split(a) or is_split(b)),int(sum(w)==3 and (is_split(a) or is_split(b))),
                    int(sum(w)==3 and sum(a)<3 and sum(b)<3),int(sum(w)==3)]
        bones[name]={key:summarize(lambda t:masks(t)[i]) for i,key in enumerate(
           ['any_local_split','hidden','no_common_positive_part','unanimous_positive'])}
    return dict(rows=result,bones=bones,
        nine=summarize(lambda t:sum(is_split(t[k])for k in SITES)),
        eleven=summarize(lambda t:sum(is_split(t[k])for k in FINE)),
        whole_not_any=[sum(tuple(map(max,zip(*(t[k]for k in SITES))))!=t['Diagnosis']for t in g)for g in pair])
