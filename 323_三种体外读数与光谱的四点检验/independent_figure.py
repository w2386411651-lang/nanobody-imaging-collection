"""Independent source, exploratory contrast. Analyze graph geometry, not assay conditions."""
from pathlib import Path
import json,sys,hashlib,logging
root=Path(__file__).resolve().parent
cols=(196,248,300)
assert cols[0]+cols[2]==2*cols[1]
def source(p):
    from pypdf import PdfReader
    import numpy as np
    logging.disable(logging.WARNING)
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='08696d3a6037af1b075e43b3922c9c02fef6eee3b886496ebcdad4de6d3e8293'
    im=max((z.image for z in PdfReader(p).pages[10].images),key=lambda z:z.width)
    assert hashlib.sha256(im.tobytes()).hexdigest()=='e2fb228d3e13739053fcb5732a8e4778e407e6e44a1e3fdf7f1b5fc78c467b89'
    mat=np.asarray(im,dtype=int)[630:1210]
    # Literal four-wavelength transfer from 2007. The last red point
    # cannot be independently read using the assigned red-channel rule.
    hits=[]
    for t in (205,228,234,250):
        x=int(round(153+10.07*(t-200)))
        r,g,b=mat[:,x-2:x+3,:].transpose(2,0,1)
        y=np.arange(len(r))[:,None]
        hits.append(int(((r>155)&(r-g>90)&(r-b>100)&(y>110)&(y<400)).sum()))
    assert hits==[143,7,5,0]
    print('Red pixels at original four cuts',hits)
    out={}
    for width in (1,2,3,4):
      for tweak in (-12,0,12):
        part={k:[] for k in ['red','solid','dashed','blue','cyan']}
        for x,divide in zip(cols,(451,493,460)):
            rgb=mat[:,x-width:x+width+1,:]
            r,g,b=rgb.transpose((2,0,1)); y=np.arange(len(r))[:,None]
            ink=(np.max(rgb,axis=2)<100+tweak)&(np.ptp(rgb,axis=2)<45)&(y>400)&(y<572)
            masks=dict(red=(r>155-tweak)&(r-g>90-tweak)&(r-b>100-tweak)&(y>115)&(y<390),
              solid=ink&(y>=divide),dashed=ink&(y<divide),
              blue=(b>160-tweak)&(b-r>65-tweak)&(b-g>40-tweak)&(y>370)&(y<572),
              cyan=(b-r>50-tweak)&(g-r>50-tweak)&(b>182-tweak)&(abs(b-g)<32)&(y>330)&(y<575))
            for name,mask in masks.items():
                t=np.where(mask)[0]
                part[name].append([int(t.min()),int(t.max())] if len(t) else None)
        out[str(width)+','+str(tweak)]=part
    return out
def contrast(boxes,extra):
    # Image rows increase downwards. For an upward axis the contrast is
    # mean(end rows) minus middle row, invariant to vertical translation.
    if any(t is None for t in boxes):return None
    l,m,r=boxes
    return [(l[0]+r[0])/2-m[1]-2*extra,(l[1]+r[1])/2-m[0]+2*extra]
def run(raw):
    ret={}
    for (key,d) in raw.items():
        ret[key]={k:contrast(v,4) for k,v in d.items()}
    return ret
def certified(r):return all(r[k] and r[k][1]<0 for k in ['red','solid','dashed']) and bool(r['blue'] and r['blue'][0]>0)
if __name__=='__main__':
    path=root/'columns.json'
    if len(sys.argv)>1:
        d=source(Path(sys.argv[1]))
        if '--save' in sys.argv:path.write_text(json.dumps(d,indent=2)+'\n',encoding='utf8')
        else:assert d==json.loads(path.read_bytes())
    else:d=json.loads(path.read_bytes())
    r=run(d);print(d['2,0']);print(r['2,0'])
    assert certified(r['2,0'])
    print('sensitivity',[(k,certified(v)) for k,v in r.items()])
    for t in (4,6,7,8):
        print('extra row margin',t,certified({k:contrast(v,t) for k,v in d['2,0'].items()}))
