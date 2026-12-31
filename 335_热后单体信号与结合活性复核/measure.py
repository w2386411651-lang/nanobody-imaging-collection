"""Figure-level signal metrology. Input is the published raster in the university PDF."""
import logging
from pypdf import PdfReader
import numpy as np
from itertools import product

def images(path):
    logging.getLogger('pypdf').setLevel(logging.ERROR)
    doc=PdfReader(path)
    def get(p,size):
        match=[m.image.convert('L') for m in doc.pages[p-1].images if m.image.size==size]
        assert len(match)==1
        return np.asarray(match[0])
    assert 'FIGURE 4.' in doc.pages[6].extract_text()
    assert 'FIGURE 10.' in doc.pages[10].extract_text()
    return get(7,(750,2268)),get(11,(1400,1317))

def spans(mask,offset=0,gap=1):
    t=np.flatnonzero(mask)+offset
    return [(int(a[0]),int(a[-1])) for a in np.split(t,np.flatnonzero(np.diff(t)>gap)+1) if a.size]

def norm(y,base,top,pad=0,err=0):
    # All four endpoints are allowed to vary. y increases down the raster.
    assert top+pad<base-pad
    z=[(b-v)/(b-t) for v in (y-err-pad,y+err+pad) for b in (base-pad,base+pad)
       for t in (top-pad,top+pad)]
    return [max(0,min(z)),max(z)]

def binding4(img):
    # Nine marker centers from the original chart. Check their ink footprints,
    # including visible error bars. x cover is used only to choose the nearest group.
    raw=[(145,373,13),(198,350,13),(320,416,13),(372,430,26),(442,448,13),
         (494,449,13),(547,450,13),(669,432,13),(722,467,13)]
    for x,y,h in raw:
        ink=img[y-13:y+14,x-13:x+14]<150
        assert ink.sum()>140 and ink[:5].any() and ink[-5:].any()
    # Log-axis reference spacing; the article's own rounded mass/molar equivalence.
    xmain=[180,354,528.5,703.5]
    u,v=np.polyfit(np.arange(4),xmain,1)
    x=v+u*np.log10(130.)
    i=np.argmin([abs(x-a) for a,_,_ in raw]).item()
    assert i==6 and abs(x-raw[i][0])<3
    a,b=629.5,22.
    assert img[21:24,200:700].mean()<140 and img[628:632,200:700].mean()<140
    return {'n':len(raw),'ordinal':i+1,'log_axis_offset_px':float(x-raw[i][0]),
        'center':norm(raw[i][1],a,b)[0],
        'all_centers_range':[min((a-y)/(a-b) for _,y,_ in raw),max((a-y)/(a-b) for _,y,_ in raw)],
        'scenarios':{str(p):{
            'visible_bars':norm(raw[i][1],a,b,p,4),
            'marker':norm(raw[i][1],a,b,p,raw[i][2]),
            'all_lower':min(norm(y,a,b,p,h)[0] for _,y,h in raw),
            'all_upper':max(norm(y,a,b,p,h)[1] for _,y,h in raw)}
            for p in (0,2,4,8)}}

def traces(img,cut=150):
    # Mask figure annotations. 4B traces have different baselines and are not stacked areas.
    z=[]
    for x in range(286,489):
        start=954 if 292<=x<=422 else (1178 if x==423 else 1181)
        seg=spans(img[start:1280,x]<cut,start,4)
        assert len(seg)>=2
        z.append(seg[:2])
    z=np.array(z,dtype=float).transpose(1,0,2)
    mid=z.mean(axis=2)
    assert abs(np.diff(mid,axis=1)).max()<=16 and (mid[1]-mid[0]).min()>50
    return z

def features(z,left,right,style,pad=0,edge=False):
    a=z[left-286:right-285]
    x=np.arange(len(a))
    mid=a.mean(axis=1)
    lo,hi=a.T if edge else (mid,mid)
    def baseline(y):
        if style=='line':return np.linspace(y[0],y[-1],len(y))
        if style=='flat':return np.full(len(y),.5*(y[0]+y[-1]))
        raise ValueError(style)
    center=np.maximum(0,baseline(mid)-mid)
    lower=np.maximum(0,baseline(lo)-hi-2*pad)
    upper=np.maximum(0,baseline(hi)-lo+2*pad)
    assert np.all(lower<=center+1e-9) and np.all(center<=upper+1e-9)
    def metrics(t):return np.array([np.max(t),np.trapezoid(t)])
    # Centerline half-height width. Relative horizontal units suffice.
    idx=np.flatnonzero(center>=center.max()/2)
    assert np.all(np.diff(idx)==1)
    return metrics(center),metrics(lower),metrics(upper),len(idx)

def profile(g):
    ref=features(g[0],288,479,'line')
    cycle=features(g[1],288,479,'line')
    r=cycle[0]/ref[0]
    return {'height':r[0],'window_area':r[1],'width_ratio':cycle[3]/ref[3],
        'reference_width_px':ref[3],'second_width_px':cycle[3],
        'reference_height_px':ref[0][0],'second_height_px':cycle[0][0]}

def mono4(img,binding):
    layers=[traces(img,cut) for cut in (100,150,200)]
    out={'central':profile(layers[1]),'ranges':{}}
    for pad,edge in [(0,False),(0,True),(2,True),(4,True),(8,True)]:
        br=[]
        for layer,l,r,style in product(layers,[286,288,302,314,322],[450,463,479,488],['line','flat']):
            a,b=[features(z,l,r,style,pad,edge) for z in layer]
            assert (a[1]>0).all()
            br.append([b[1]/a[2],b[2]/a[1]])
        mn,mx=np.min(np.array(br)[:,0,:],axis=0),np.max(np.array(br)[:,1,:],axis=0)
        h=[mn[0],mx[0]]
        area=[mn[1],mx[1]]
        vals=binding['scenarios'][str(pad)]
        band=vals['marker']
        out['ranges'][str(pad) if edge else 'centers']={
            'scenarios':len(br),'height':h,'window_area':area,
            'height_excess_min':h[0]-band[1],'window_excess_min':area[0]-band[1],
            'gap_all_height':h[0]-vals['all_upper'],'gap_all_area':area[0]-vals['all_upper'],
            'height_over_binding':[h[0]/band[1],h[1]/band[0]],
            'area_over_binding':[area[0]/band[1],area[1]/band[0]]}
    return out
