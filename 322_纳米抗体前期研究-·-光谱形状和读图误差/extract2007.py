"""Extract only chart path geometry. Input is the public PDF, not a screenshot."""
import sys,hashlib,json
from pathlib import Path
from collections import defaultdict
import pdfplumber
from math import hypot
root=Path(__file__).resolve().parent
pdf=Path(sys.argv[1]) if len(sys.argv)>1 else root/'inputs/study.pdf'
assert hashlib.sha256(pdf.read_bytes()).hexdigest()=='05cd8c6ec394f6a3a5da5c2d8eba9ad3a44d8911ca8e7a2c3a4a2ac7794c7e2a'
cd={k:[] for k in ('N','D','R')}
sec={}
def points(obj):
    x=[]
    for op,*c in obj['path']:
        assert op in ('m','l','c')
        if op=='c':
            a,b,d,e=x[-1],*c
            for i in range(1,17):
                t=i/16;s=1-t
                x.append(tuple(s**3*a[j]+3*s*s*t*b[j]+3*s*t*t*d[j]+t**3*e[j] for j in range(2)))
        else:x.append(c[0])
    return [[round(a,6),round(b,6)] for a,b in x]
with pdfplumber.open(pdf) as doc:
    p=doc.pages[3]
    yields=[float(w['text']) for w in doc.pages[2].extract_words() if 486<w['x0']<495 and 407<w['top']<442]
    assert yields==[7.8,8.5]
    bars=[]
    for rect in sorted(p.rects,key=lambda z:z['x0']):
        if not (rect['fill'] and rect['non_stroking_color']==(.58824,)*3):continue
        x=(rect['x0']+rect['x1'])/2
        ends=[l for l in p.lines if abs((l['x0']+l['x1'])/2-x)<.25 and 2<l['width']<3 and l['top']<205]
        assert len(ends)==2
        bars.append([round(z,6) for z in [rect['bottom'],rect['top'],max(t['top'] for t in ends),min(t['top'] for t in ends)]])
    assert len(bars)==4
    for item in p.lines+p.curves:
        if abs(item['linewidth']-.987)<.002:
            key={(0.,.2,0.):'N',(0.,0.,1.):'D',(1.,0.,0.):'R'}[item['stroking_color']]
            pts=points(item)
            cd[key].append(pts)
        if len(item.get('pts',[]))>300:
            key=('upper' if item['top']<500 else 'lower')+('_sample' if item['stroking_color']==(0.,0.,1.) else '_scale')
            assert key not in sec
            sec[key]=points(item)
    assert len(sec)==4
    xticks=sorted(round(l['x0'],6) for l in p.lines if 570<l['top']<571 and 2<l['height']<2.1)
    yticks=sorted(round(l['top'],6) for l in p.lines if 102<l['x0']<103 and 2<l['width']<2.1)
    assert len(xticks)==6 and len(yticks)==7
out=dict(x=xticks,y=yticks,cd=cd,sec=sec,bars=bars,yields=yields)
b=(json.dumps(out,sort_keys=True,separators=(',',':'))+'\n').encode()
path=root/'chart_paths.json'
if '--save' in sys.argv:path.write_bytes(b)
else:assert b==path.read_bytes()
print('Verified source and extracted paths',len(b),xticks,yticks,bars)
