"""Extract the intervals used by the paper. Requires the source files as documented."""
import sys,json,logging
from pathlib import Path
import numpy as np
from read_chart import *
root=Path(__file__).resolve().parent
def panel(im,lams,width=2):
 B=[];ink=[]
 for t in lams:
    x=round(153+10.07*(t-200));rgb=im[:,x-width:x+width+1];r,g,b=rgb.transpose(2,0,1);y=np.arange(len(r))[:,None]
    black=(np.max(rgb,axis=2)<100)&(np.ptp(rgb,axis=2)<45)&(y>400)&(y<572)
    red=(r>155)&(r-g>90)&(r-b>100)&(y>115)&(y<390)
    blue=(b>160)&(b-r>65)&(b-g>40)&(y>370)&(y<572)
    green=(g>160)&(g-r>45)&(g-b>45)&(b>90)&(abs(r-b)<50)&(y>370)&(y<480)
    cyan=(b-r>50)&(g-r>50)&(b>182)&(abs(b-g)<32)&(y>330)&(y<575)
    v=[];m=[]
    for c in [red,black,blue,green,cyan]:
        a=np.where(c)[0]
        v.append([350-max(a),350-min(a)] if len(a) else [np.nan]*2);m.append(len(a))
    B.append(v);ink.append(m)
 return np.array(B),np.array(ink)

def make(folder):
    from pypdf import PdfReader
    logging.disable(logging.WARNING)
    I=ike(folder/'figure2.png');J=ike(folder/'figure2_web.jpg',True);P=arc(folder/'arc.tif')
    assert hashlib.sha256((folder/'og14.pdf').read_bytes()).hexdigest()=='08696d3a6037af1b075e43b3922c9c02fef6eee3b886496ebcdad4de6d3e8293'
    old=np.asarray(max((z.image for z in PdfReader(folder/'og14.pdf').pages[10].images),key=lambda x:x.width),int)[630:1210]
    out={}
    def put(name,lams,B):
        # Store missing coordinates explicitly, without filling them from other curves.
        out[name]=dict(x=np.round(lams,5).tolist(),B=np.where(np.isfinite(B),B,None).tolist())
    grids={'main':np.arange(203,251),'full':np.arange(200,261),'dense':np.arange(203,250.01,.15)}
    for tag in ('I-C','I-D'):
        for name,w,p,m,f in [('main',1,.5,1,0),('two',1,.5,2,0),('three',1,.5,3,0),('narrow',0,.5,1,0),('wide',2,.5,1,0),('extra',1,1.,1,0),('full',1,.5,1,0),('dense',1,.5,1,0),('loose',1,.5,1,-15),('strict',1,.5,1,15),('web',1,.5,1,0)]:
            l=grids.get(name,grids['main'])
            put(tag+'_'+name,l,read(prepare(J if name=='web' else I,tag,f),l,w,p,m))
    for tag in ('P-B','P-C','P-D'):
        l=np.arange(190,251) if tag=='P-B' else np.arange(180,281)
        for name,w,p,m in [('main',1,.5,1),('two',1,.5,2),('three',1,.5,3),('wide',2,.5,1),('widepad',4,2.5,1),('pad',1,2.5,1)]:
            put(tag+'_'+name,l,read(prepare(P,tag),l,w,p,m))
    l=np.arange(204,219)
    for w in [1,2,3]:
        a,n=panel(old,l,width=w)
        # Black strip is the union hull of BOTH black references, not a new trace.
        put('old'+str(w),l,a[:,:3])
    return out
if __name__=='__main__':
    out=make(Path(sys.argv[1]))
    path=root/'intervals.json'
    if '--save' in sys.argv:path.write_text(json.dumps(out,separators=(',',':'),allow_nan=False)+'\n',encoding='utf8')
    else:assert out==json.loads(path.read_bytes())
    print('PASS',len(out),'views')
