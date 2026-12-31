"""Article checks and aggregate rank constraints. No individual data are exported."""
from hashlib import sha256
from itertools import combinations,product
from io import BytesIO
from pathlib import Path
from statistics import median
from fractions import Fraction as F
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from collections import Counter
import re

ROOT=Path(__file__).resolve().parent
BASE="https://pmc-oa-opendata.s3.amazonaws.com/PMC12081918.1/"
FILES={
"PMC12081918.pdf":("PMC12081918.1.pdf","eaf5ddc892e0becc092e792c98a7a5578e88ca8a6c2b5d0c29ab70b6294961f2"),
"PMC12081918.xml":("PMC12081918.1.xml","f22f097880ed48467b0d2f9830dcdd483187919024c6b86cd86054dead7f00d0"),
"uk.docx":("41416_2025_2991_MOESM1_ESM.docx","282a71761bedac75d4b1fc858b6e607ca352bcaeb2fe2b4d95fe5930d3fc649e")}

def require(condition,label):
    if not condition:raise ValueError(label)

def source(folder):
    from urllib.request import urlopen
    data={}
    for name,(slug,digest) in FILES.items():
        if folder is None:
            with urlopen(BASE+slug,timeout=100)as fd:raw=fd.read()
        else:raw=(Path(folder)/name).read_bytes()
        require(sha256(raw).hexdigest()==digest,'Check source version: '+name)
        data[name]=raw
    root=ET.fromstring(data['PMC12081918.xml'])
    require(root.findtext(".//article-id[@pub-id-type='doi']")=='10.1038/s41416-025-02991-w','DOI')
    body=' '.join(''.join(root.find('.//body').itertext()).split())
    for phrase in ['P values are one-sided','10/13 patients','40% (n = 4) received pembrolizumab alone',
                   'Of the 3 non-responders, 1 patient received pembrolizumab alone','mean 42.40%',
                   'mean 23.33%','3.19 (n = 10','2.02 (n = 3','median 1.92','1.87, upper quartile 2.28']:
        require(phrase in body,'Check article summary: '+phrase)
    return data

def pathology(raw):
    with ZipFile(BytesIO(raw['uk.docx'])) as z:
        doc=ET.fromstring(z.read('word/document.xml'))
    rows=[[(''.join(a.text or '' for a in c.findall('.//{*}t'))) for c in row.findall('{*}tc')]
          for row in doc.find('.//{*}tbl').findall('{*}tr')]
    require(len(rows)==16 and 'SP263' in rows[0][9] and '9 weeks' in rows[0][-1],'Assay')
    observed=[]
    missed=[]
    for r in rows[1:]:
        require(r[7].startswith('pembrolizumab') and (r[-1]=='--')==(r[-3]=='--'),'Treatments and follow-up')
        x=int(re.match(r'\d+',r[9])[0])
        # 0 = monotherapy, 1 = combination
        (missed if r[-1]=='--' else observed).append((x,int('+' in r[7])))
    require(len(observed)==13 and len(missed)==2,'Observed participants')
    # Search only the unordered score-by-arm margins. Rounded group means
    # constrain the sums to integers 70 and 424. No scan labels are matched.
    found=set()
    for ns in combinations(range(13),3):
        n=tuple(sorted(observed[j] for j in ns))
        r=tuple(sorted(v for j,v in enumerate(observed) if j not in ns))
        if sum(s for s,a in n)!=70 or sum(s for s,a in r)!=424:continue
        if sum(a for s,a in n)!=2 or sum(a for s,a in r)!=6:continue
        if median([s for s,a in n])!=0 or median([s for s,a in r])!=28.5:continue
        found.add((r,n))
    require(len(found)==1,'Nonunique TPS margins')
    return next(iter(found)),tuple(missed)

def vectors(raw):
    import pdfplumber
    with pdfplumber.open(BytesIO(raw['PMC12081918.pdf']))as f:
        p=f.pages[5]
        ticks=sorted(x['x0'] for x in p.lines if x['x0']>335 and x['height']>3 and x['height']<4 and x['width']<.01)
        ys=sorted(x['top']for x in p.lines if x['width']>125)
        require(len(ticks)==6 and len(ys)==5,'Ticks')
        scale=(ticks[-1]-ticks[0])/5
        dy=(ys[-1]-ys[0])/200
        require(all(abs(y-ys[1]-dy*50*(i-1))<.005 for i,y in enumerate(ys)),'Vertical calibration')
        require(all(abs(x-ticks[0]-scale*i)<.005 for i,x in enumerate(ticks)),'Horizontal calibration')
        pts=[]
        for a in p.curves:
            if abs(a['width']-2.48)>.02 or a['top']>160:continue
            ink=a['non_stroking_color']
            require(len(ink)==4 and (ink[0]<.4 or ink[0]>.9),'Colour key')
            pts.append((((a['x0']+a['x1'])/2-ticks[0])/scale,
                        (ys[1]-(a['top']+a['bottom'])/2)/dy,int(ink[0]>.9)))
    require(len(pts)==13 and sum(p[2] for p in pts)==8,'Vector marks')
    return pts

def feasible(pts,tol):
    # The paper reports mean and median in each group, plus the two
    # extremal nonresponse whiskers for n=3. Do not classify via ordinate.
    out=[]
    for ix in combinations(range(13),3):
        n=sorted((pts[i][0],pts[i][2]) for i in ix)
        r=sorted((s,a) for i,(s,y,a) in enumerate(pts) if i not in ix)
        if sum(a for s,a in n)!=2:continue
        u=[s for s,a in n]
        v=[s for s,a in r]
        tests=[(sum(u)/3,2.02),(sum(v)/10,3.19),(median(u),1.92),(median(v),3.31),
               (u[0],1.87),(u[-1],2.28)]
        if max(abs(x-y)for x,y in tests)<=tol:out.append((tuple(r),tuple(n)))
    return out

def compressed(rows):
    # Keep only the comparison information. Scores are converted to
    # equivalence classes of the rank order including ties.
    values=sorted(set(s for g in rows for s,a in g))
    return tuple(tuple(sorted((values.index(s),a)for s,a in g)) for g in rows)

def imaging(pts):
    checks={}
    for e in (.005,.01,.04,.08):
        options=feasible(pts,e)
        require(len(options)>0,'No compatible partition')
        ranks={compressed(c) for c in options}
        checks[str(e)]={'compatible_splits':len(options),'distinct_margins':len(ranks)}
        require(len(ranks)==1 and len(options)==2,'Check anonymous score constraints')
    pos,neg=feasible(pts,.005)[0]
    # The only unresolved cross-group pair has coincident printed scores.
    delta=sorted(abs(x-y)for x,a in pos for y,b in neg)
    require(delta[0]<1e-7 and delta[1]>.15,'Cross-group separation')
    a,b=compressed((pos,neg))
    ties=set(s for s,_ in a)&set(s for s,_ in b)
    require(len(ties)==1,'Number of ties')
    center,=ties
    require(sum(s==center for s,_ in a+b)==2,'Multiplicity')
    scenarios={}
    for change in (-1,0,1):
        x=tuple((3*s+(change if s==center else 0),t)for s,t in a)
        y=tuple((3*s,t) for s,t in b)
        scenarios[change]=(x,y)
    return scenarios,checks

def score(x,y):
    return 2*int(x>y)+int(x==y)

def payload(groups):
    # Return doubled win scores. Nonresponses ordered by arm then score.
    r,n=groups
    n=sorted(n,key=lambda p:(p[1],p[0]))
    r=sorted(r,key=lambda p:(p[1],p[0]))
    require([a for _,a in n]==[0,1,1] and [a for _,a in r]==[0]*4+[1]*6,'Arm sizes')
    return tuple(tuple(score(x,y) for y,b in n)for x,a in r)

def sensitivity(pts,rad):
    # Per-coordinate outer perturbation on fixed compatible partitions.
    options=feasible(pts,.08)
    out=[]
    for r,n in options:
        for sign in (-1,1):
            block=([(s+sign*rad,a)for s,a in r],[(s-sign*rad,a)for s,a in n])
            mat=payload(block)
            out.append([sum(map(sum,mat)),
                sum(k for i,v in enumerate(mat)for j,k in enumerate(v)if (i<4)==(j==0)),
                sum(a[1]+a[2] for a in mat)])
    return [list(t) for t in zip(map(min,zip(*out)),map(max,zip(*out)))]
