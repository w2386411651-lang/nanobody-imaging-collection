"""Reproduce aggregate counts only. Never export identifiers or sample-level records."""
import hashlib,json,logging,re
from math import inf
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from statistics import mean
import xml.etree.ElementTree as ET
from pypdf import PdfReader
from counts import band,counts,report,widen,breakup
from visible import visible

def verify(d):
    src=json.loads(Path(__file__).with_name('sources.json').read_text())
    for name,(url,digest) in src.items():
        if hashlib.sha256((d/name).read_bytes()).hexdigest()!=digest:raise ValueError('source changed: '+name)

def txt(element):
    return ' '.join(''.join(element.itertext()).split())

def simple(d):
    x=ET.parse(d/'11845643.xml')
    tab=x.find('.//table-wrap[@id="Tab2"]')
    assert 'NA = no aggregation' in txt(tab) and 'no aggregation at temperatures below 95' in txt(x.getroot())
    assert txt(tab.find('.//thead')).endswith('Tm (°C)Tagg (°C)')
    def split(cell):
        if txt(cell)=='NA':return (F(95),inf),F(0)
        a,b=txt(cell).split('±')
        return F(a.strip()),F(b.strip())
    src=[[split(c) for c in r.findall('td')[-2:]] for r in tab.findall('.//tbody/tr')]
    obs=[(a,b) for (a,s),(b,t) in src]
    clean=[(a,b) for a,b in obs if not isinstance(b,tuple)]
    assert (len(obs),len(clean))==(6,4)
    def plus(rows):
        result=report([(a,b) for (a,s),(b,t) in rows])
        for key,h in [('printed_pm',0),('pm_round',F('0.05'))]:
            result[key]=counts([(band(a,s+h),band(b,t+h)) for (a,s),(b,t) in rows])
        return result
    hsp=plus(src)
    hsp4=plus([r for r in src if not isinstance(r[1][0],tuple)])
    unknown=report([(a,None if isinstance(b,tuple) else b) for a,b in obs])
    # Restore all possible subsets of the two non-detections.
    idx=[i for i,(a,b) in enumerate(obs) if isinstance(b,tuple)]
    sensitivity={}
    for k in range(len(idx)+1):
        alts=[report([(x,None if i in idx and i not in keep else y)
                      for i,(x,y) in enumerate(obs)]) for keep in combinations(idx,k)]
        sensitivity[str(k)]={}
        for key in ('center','half','one','half_round','one_round'):
            values=[o[key]['reverse'] for o in alts]
            sensitivity[str(k)][key]=[min(values),max(values)]
    # Verify the finite-vs-censored cross count independently by Tm ordering.
    for tag,eps in [('center',0),('half',F('.5')),('one',1),('half_round',F('.55'))]:
        cross=sum(x>obs[i][0]+2*eps and y+2*eps<95 for i in idx for x,y in clean)
        assert cross+hsp4[tag]['reverse']==hsp[tag]['reverse']
    top=max((b[0]-a,cap[0]-b[1]) for a,cap in obs if isinstance(cap,tuple) for b in clean if b[0]>a)
    assert max(breakup(obs))==min(top)/2
    gap={'tm':float(top[0]),'tagg_at_least':float(top[1])}
    t=ET.parse(d/'13560340.xml').find('.//table-wrap[@id="tbl2"]')
    assert 'protein aggregation begins' in txt(t) and 'Onset points (Tagg)Inflection point 1 (Tm1)' in txt(t)
    sels=[]
    for i,r in enumerate(t.findall('.//tbody/tr'),1):
        cells=list(map(txt,r.findall('td')))
        if re.fullmatch(r'Nb\s*\d+',cells[0],re.I):
            assert len(cells)==4 and cells[3]==''
            sels.append((i,F(cells[2].split()[0]),F(cells[1].split()[0])))
    assert [i for i,*_ in sels]==list(range(2,8))
    jbc=report([(x,y) for _,x,y in sels])
    # Fig 2E. Manual double reading of the two printed temperature columns.
    assert 'aggregation onset temperature' in txt(ET.parse(d/'12645727.xml').getroot())
    cea=report([(F(a),F(b)) for a,b in [('69.7','57.1'),('70.7','49.3'),('69.5','67.9')]])
    return dict(hsp=hsp,complete=hsp4,uninformative=unknown,gap=gap,jbc=jbc,cea=cea,
                usable_caps=sensitivity)

def zhang(d):
    reader=PdfReader(d/'z26.pdf')
    def page(i):return reader.pages[i-1].extract_text()
    def block(num,p,q,n):
        data=page(p)
        assert 'Table S'+str(num)+'.' in data
        key=r'VHH_(?:[a-z]\d|[A-Z]{2})'
        lines=[s for s in data.splitlines() if re.match(key,s)]
        assert len(lines)==n
        ids=[re.match(key,s).group() for s in lines]
        assert len(set(ids))==n
        pairs=[tuple(map(F,re.findall(r'\b(\d{2}\.\d)\s+(\d{2}\.\d)\b',s)[-1])) for s in lines]
        mt,ag=page(q),page(q+1)
        for s in (mt,ag):
            assert re.findall(key,s)[-3*n:]==[v for v in ids for _ in range(3)]
        def numbers(s,name):
            z=list(map(F,re.findall(name+r'\s*=\s*(\d+\.\d+)',s)))
            assert len(z)==9*n and z[::3]==z[1::3]==z[2::3]
            return [z[i:i+9:3] for i in range(0,len(z),9)]
        xs,first,second=numbers(mt,'Tm'),numbers(ag,'Tagg1'),numbers(ag,'Tagg2')
        tms=[x for x,y in pairs]
        def delta(x,y):return [abs(a-mean(b)) for a,b in zip(x,y)]
        dx=delta(tms,xs)
        d1,d2=(delta([y for x,y in pairs],z) for z in (first,second))
        # A mismatch is a result to report, never round or realign this row by hand.
        assert all(b<a for a,b in zip(d1,d2))
        assert max(dx)=={3:F('.060'),6:F(7,150)}[num]
        out={'n':n, 'table':report(pairs), 'nearer_second':sum(a>b for a,b in zip(d1,d2)),
             'max_delta_tm':float(max(dx)), 'max_delta_second':float(max(d2)),
             'min_delta_first':float(min(d1)), 'tm_beyond_rounding':sum(d>F('.055') for d in dx)}
        for label,ys in [('first',first),('second',second)]:
            out['table_tm_'+label]=report(list(zip(tms,map(mean,ys))))
            digs=F('.005'),F('.05')
            r=report(list(zip(map(mean,xs),map(mean,ys))),digs)
            ranges=[((min(a),max(a)),(min(b),max(b))) for a,b in zip(xs,ys)]
            for tag,h in [('envelope',0),('envelope_half',F('.5'))]:
                r[tag]=counts(widen(ranges,h,digs))
            out['both_fig_'+label]=r
        return ids,out
    a,one=block(3,27,7,5)
    b,two=block(6,29,13,6)
    assert set(a)&set(b)=={a[0]}=={b[0]}
    return {'S3':one,'S6':two}

def scatter(d):
    pg=PdfReader(d/'mur.pdf').pages[12]
    im=pg.images[0].image
    out={}
    for name,(_,xy,step) in zip(('left','right'),visible(im)):
        out[name]={}
        for pad in (2,4,6):
            for h in (0,F('.5'),1):
                out[name][f'px{pad}_{float(h):g}deg']=counts(widen(xy,h,tuple(pad*k for k in step)))
    return out

def compute(d):
    logging.getLogger('pypdf').setLevel(logging.ERROR)
    verify(d)
    return {'primary':simple(d),'double_signal':zhang(d),'visible':scatter(d)}
