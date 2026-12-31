"""Independent stdlib audit of Fig. 7B/7C, JCI207391, public figure data.
Use: python -B check.py path/to/pfbc.xlsx
No cross-site/tracer links. Output consists of aggregate counts, rational
scores, and conditional ranges. Differences always mean PFBC01 minus FDG.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
import json,sys
from xml.etree.ElementTree import fromstring
from zipfile import ZipFile

BC,FD='68Ga-BCMA PET/CT','18F-FDG PET/CT'
MAIN='Skull Scapula Humerus Sternum Rib Spine Pelvis Femur EMD'.split()
SITES=['Diagnosis']+MAIN+'Humeral_head Humeral_body Femoral_head Femoral_body'.split()
REL='{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id'
SOURCE='6194b05736ed650c38d328629bf7e665cb302cb7e2d2429996c08844b51d48c1'

def check(ok):
    if not ok:raise ValueError('Unexpected data or failed internal audit')

def read(path):
    check(sha256(Path(path).read_bytes()).hexdigest()==SOURCE)
    with ZipFile(path) as z:
        book=fromstring(z.read('xl/workbook.xml'))
        links={s.get('Id'):s.get('Target') for s in fromstring(z.read('xl/_rels/workbook.xml.rels'))}
        titles={s.get('name'):links[s.get(REL)] for s in book.findall('.//{*}sheet')}
        strings=[''.join(t.text or '' for t in s.iterfind('.//{*}t'))
                 for s in fromstring(z.read('xl/sharedStrings.xml'))]
        def sheet(name,width):
            data=[]
            for row in fromstring(z.read('xl/'+titles[name])).findall('.//{*}sheetData/{*}row'):
                cells=[]
                for col,c in enumerate(row):
                    check(c.get('r')==chr(65+col)+row.get('r') and c.find('{*}f') is None)
                    v=c.findtext('{*}v')
                    cells.append(strings[int(v)] if c.get('t')=='s' else v)
                check(len(cells)==width and None not in cells)
                data.append(cells)
            return data
        raw=sheet('Fig. 7B',5)
        reported=sheet('Fig. 7C',6)
    check(len(raw)==1317 and raw[0]==['Site','reader 1','reader 2','reader 3','PET'])
    check(len(reported)==21 and reported[0]==['Site','kappa','ci_lower','ci_upper','boot_samples_used','PET'])
    groups=defaultdict(Counter)
    for area,x,y,z,pet in raw[1:]:
        check(area in SITES and pet in (BC,FD) and set((x,y,z))<={'yes','no'})
        groups[area,pet][[x,y,z].count('yes')]+=1
    reference={(s,p):float(v) for s,v,_,_,_,p in reported[1:]}
    check(set(reference)==set(product(['Diagnosis']+MAIN,[BC,FD])))
    return {k:tuple(g[i] for i in range(4)) for k,g in groups.items()},reference

def stats(h):
    n=sum(h)
    votes=sum(i*m for i,m in enumerate(h))
    # Equal unordered rater pairs divided by all pairs.
    observed=sum(m*(comb(i,2)+comb(3-i,2)) for i,m in enumerate(h))
    po=Q(observed,3*n)
    p=Q(votes,3*n)
    pe=p**2+(1-p)**2
    k=(po-pe)/(1-pe) if pe!=1 else None
    return h[1]+h[2],k

def choose40(h):
    # Enumerate retained histogram counts. Multiplicities are checked
    # against independent selection of 40 labelled items.
    count=mass=und=0
    ks=[];ds=[]
    for a,b,c in product(*(range(i+1) for i in h[:3])):
        d=40-a-b-c
        if not 0<=d<=h[3]:continue
        count+=1
        t=(a,b,c,d)
        mass+=comb(h[0],a)*comb(h[1],b)*comb(h[2],c)*comb(h[3],d)
        m,k=stats(t)
        ds.append(m)
        if k is None:und+=1
        else:ks.append(k)
    check(mass==comb(sum(h),40))
    return dict(histograms=count,undefined_k_histograms=und,d=[min(ds),max(ds)],k=[min(ks),max(ks)])

def span(x,y):
    return [x[0]-y[1],x[1]-y[0]]

def readers(data,reference):
    rows={};matched=0
    for area in SITES:
        item={}
        for pet,key,n in [(BC,'PFBC01',53),(FD,'FDG',41)]:
            h=data[area,pet]
            check(sum(h)==n)
            d,k=stats(h)
            if (area,pet) in reference:
                check(abs(float(k)-reference[area,pet])<1e-12)
                matched+=1
            item[key]=dict(yes_hist=h,majority=h[2]+h[3],split=d,kappa=k,keep40=choose40(h))
        p,f=item['PFBC01']['keep40'],item['FDG']['keep40']
        delta=span(p['d'],f['d'])
        item['delta40']=dict(split=delta,split_rate=[Q(x,40) for x in delta],kappa_defined_only=span(p['k'],f['k']))
        rows[area]=item
    check(matched==20)
    totals={g:sum(rows[s][g]['split'] for s in MAIN) for g in ('PFBC01','FDG')}
    totals['delta40_outer']=[sum(rows[s]['delta40']['split'][i] for s in MAIN) for i in range(2)]
    return dict(verified_kappas=matched,sites=rows,nine_sites=totals)

def half_up(x):
    return int(1000*x+Q(1,2))

def binom_bound(h,n,lower):
    # Clopper-Pearson via exact dyadic bisection for binomial tails.
    lo,hi=Q(0),Q(1)
    for _ in range(42):
        mid=(lo+hi)/2
        a,b=mid.numerator,mid.denominator
        # lower endpoint solves P(X>=h)=.025. upper solves P(X<=h)=.025
        if lower:
            left=40*sum(comb(n,j)*a**j*(b-a)**(n-j) for j in range(h,n+1))<b**n
        else:
            left=40*sum(comb(n,j)*a**j*(b-a)**(n-j) for j in range(h+1))>b**n
        if left:lo=mid
        else:hi=mid
    check(half_up(lo)==half_up(hi))
    return half_up(lo)

def diagnosis(rates,low,high):
    # Search independent totals to 100. Order is TP,FN,TN,FP.
    def pairs(t):
        return [(a,n-a) for n in range(2,101) for a in range(1,n) if half_up(Q(a,n))==t]
    out={}
    for (tp,fn),(tn,fp) in product(pairs(rates[0]),pairs(rates[1])):
        if tp+fn+tn+fp>100:continue
        frac=[(tp,tp+fn),(tn,tn+fp),(tp,tp+fp),(tn,tn+fn)]
        if [half_up(Q(a,n)) for a,n in frac]!=rates:continue
        if [binom_bound(a,n,True) for a,n in frac]!=low:continue
        if [binom_bound(a,n,False) for a,n in frac]!=high:continue
        out[tp+fn+tn+fp]=[tp,fn,tn,fp]
    check(len(out)==1)
    return next(iter(out.values()))

def keep40(table):
    # Among 40, key by reference-positive count.
    tp,fn,tn,fp=table
    for a,b,c in product(range(tp+1),range(fn+1),range(tn+1)):
        d=40-a-b-c
        if 0<=d<=fp:yield (a+b,a,c)

def paired(rows):
    # Independently transcribed tenths of percentage points, Fig. 7B.
    p=diagnosis([969,714,838,938],[838,478,680,698],[999,887,938,998])
    f=diagnosis([846,600,786,692],[651,323,590,386],[956,837,917,909])
    for key,t in [('PFBC01',p),('FDG',f)]:
        check(rows['Diagnosis'][key]['majority']==t[0]+t[3])
        check(sum(rows['Diagnosis'][key]['yes_hist'])==sum(t))
    cells=set()
    for (n,a,b),(m,c,d) in product(keep40(p),keep40(f)):
        if n!=m:continue
        for bothpos in range(max(0,a+c-n),min(a,c)+1):
            for bothneg in range(max(0,b+d-(40-n)),min(b,d)+1):
                win=a+b-bothpos-bothneg
                loss=c+d-bothpos-bothneg
                du=win+loss
                exact=min(Q(1),Q(2*sum(comb(du,i) for i in range(min(win,loss)+1)),2**du))
                cells.add((n,a-c,b-d,win-loss,Q(a-c,n),Q(b-d,40-n),win,loss,exact))
    keys='ref_positive tp tn correct sensitivity specificity pfbc_only_correct fdg_only_correct mcnemar_twosided'.split()
    return dict(PFBC01=p,FDG=f,order='TP,FN,TN,FP',
        conditional_40={k:[min(x[i] for x in cells),max(x[i] for x in cells)] for i,k in enumerate(keys)})

def main(path):
    data,ref=read(path)
    r=readers(data,ref)
    r['diagnostic']=paired(r['sites'])
    print(json.dumps(r,default=str,indent=2))

if __name__=='__main__':main(sys.argv[1])
