"""Read marker/error extents from two published renderings. Does not perform image editing."""
from pathlib import Path
from urllib.request import urlopen
from xml.etree import ElementTree as ET
import json,hashlib,csv,io,sys,logging
import numpy as np
from PIL import Image

meta=json.loads(Path('sources.json').read_bytes())
def check(b,key):
    if hashlib.sha256(b).hexdigest()!=meta[key]['sha256']:raise ValueError('changed: '+key)
def source(fetch):
    from pypdf import PdfReader
    logging.disable(logging.WARNING)
    d=Path('inputs');d.mkdir(exist_ok=True)
    for key in ['main.pdf','main.xml','fig2.jpg','extra.pdf']:
        file=d/key
        if file.is_file():b=file.read_bytes()
        elif fetch:
            with urlopen(meta[key]['url'],timeout=80) as response:b=response.read()
        else:raise FileNotFoundError('See README.md for '+key)
        check(b,key)
        if not file.exists():file.write_bytes(b)
    p=PdfReader(d/'main.pdf').pages[2]
    original=np.asarray(p.images['/Im0'].image.convert('RGB'))
    assert np.array_equal(original,np.array(Image.open('figure2.png').convert('RGB')))
    assert (d/'fig2.jpg').read_bytes()==Path('figure2_web.jpg').read_bytes()
    doc=ET.parse(d/'main.xml')
    assert doc.findtext('.//article-id[@pub-id-type="doi"]')=='10.1038/s41598-021-98977-8'
    cap=''.join(doc.find('.//fig[@id="Fig2"]/caption').itertext())
    assert 'standard deviations' in cap and 'independently repeated three times' in cap
    assert len(PdfReader(d/'extra.pdf').pages)==7

def masks(A,minimum):
    r,g,b=A.transpose(2,0,1)
    return {'red':(r-g>=minimum)&(r-b>=.58*(r-g))&(r>=164),
            'purple':(r-g>=minimum)&(b-g>=.68*(r-g))&(r>=138)}
def read(A,window,threshold,web=False):
    colors=masks(A,threshold)
    # Numbering begins with the first visible point. Intervals cover every colored pixel.
    if web:panels={'B':(182.5,37.5,767,[(2,552),(3,594),(4,637),(5,680),(6,723)])}
    else:panels={'A':(278,42.75,539,[(5,410),(6,475),(7,539)]),
                 'B':(275,56,1152,[(2,829),(3,893),(4,957),(5,1022),(6,1087),(7,1152)])}
    out=[]
    for panel,(zero,scale,edge,pos) in panels.items():
        for i,x in pos:
            top,bottom=(72,190) if web else (108,286)
            row=[panel,i,x,zero,scale]
            for mask in colors.values():
                z=mask[top:bottom,x-window:min(x+window+1,edge)]
                y=np.where(z.any(axis=1))[0]+top
                if not len(y):raise ValueError((panel,i,'no color'))
                row.extend([int(min(y)),int(max(y))])
            out.append(row)
    return out
def encoded(rows):
    b=io.StringIO(newline='')
    w=csv.writer(b,lineterminator='\n')
    w.writerow(['panel','position','x','zero','px_per_unit','r_top','r_bottom','p_top','p_bottom'])
    w.writerows(rows)
    return b.getvalue().encode()
def outputs():
    check(Path('figure2.png').read_bytes(),'embedded')
    check(Path('figure2_web.jpg').read_bytes(),'fig2.jpg')
    a=np.asarray(Image.open('figure2.png').convert('RGB'),dtype=np.int16)
    assert a.shape==(855,1181,3)
    # Zero tick at the left axis; main chart B only.
    tick=(a[260:284,743:753].max(axis=2)<186).sum(axis=1)
    assert list(np.where(tick>=7)[0]+260)==[274,275,276]
    w=np.asarray(Image.open('figure2_web.jpg').convert('RGB'),dtype=np.int16)
    assert w.shape==(569,786,3)
    tick2=(w[174:189,493:502].max(axis=2)<190).sum(axis=1)
    assert list(np.where(tick2>=7)[0]+174)==[182,183]
    rows=read(a,5,12)
    alt=[dict(window=h,threshold=t,boxes=read(a,h,t)) for h in (3,4,5) for t in (12,20,30,45,60)]
    assert all(all(all(r[5+k]<=s[5+k] and s[6+k]<=r[6+k] for k in [0,2]) for r,s in zip(rows,e['boxes'])) for e in alt)
    # Independent check of the visible vertical span, separately from the ELISA ratios.
    vals={}
    for panel,x1,x2 in [('C',144,338),('D',756,951)]:
        vals[panel]={}
        for t in [18,30,45,60,90]:
            side={}
            for color,mask in masks(a[560:733,x1:x2+1],t).items():
                y=np.where(mask)[0]+560
                side[color]=[int(min(y)),int(max(y)),int(mask.any(axis=0).sum()),x2+1-x1]
            vals[panel][str(t)]=side
    # Web JPEG, image-specific thresholds to separate compressed pigments.
    return {'pixels.csv':encoded(rows),'web_pixels.csv':encoded(read(w,3,22,True)),
            'settings.json':(json.dumps(alt,separators=(',',':'))+'\n').encode(),
            'spectral.json':(json.dumps(vals,indent=2)+'\n').encode()}
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    if '--source' in sys.argv or '--fetch' in sys.argv:source('--fetch' in sys.argv)
    for k,v in outputs().items():
        if '--write' in sys.argv:Path(k).write_bytes(v)
        else:assert v==Path(k).read_bytes(),k
    print('PASS | 2 renderings, 15 settings, visible signal extents')
