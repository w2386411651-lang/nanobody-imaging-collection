"""Read printed figures as optical records. Pixel indexes are zero-based."""
from pathlib import Path
import hashlib,json,logging
import numpy as np
from pypdf import PdfReader

def originals(root):
    src=json.loads(Path('sources.json').read_text('utf-8'))
    data=root/'kib.pdf'
    if hashlib.sha256(data.read_bytes()).hexdigest()!=src[data.name][1]:
        raise ValueError('unexpected source PDF')
    logging.getLogger('pypdf').setLevel(logging.ERROR)
    pdf=PdfReader(data)
    def text(n):return ' '.join(pdf.pages[n-1].extract_text().split())
    assert len(pdf.pages)==108 and '80 %' in text(49) and '80%' in text(49)
    assert 'Figure 2.10.' in text(60) and 'Figure 2.14.' in text(64)
    assert 'too low' in text(64) and 'Table 2.3.' in text(66)
    assert '3140 ± 53' in text(65) and '2716 ± 165' in text(65)
    im=np.array(pdf.pages[59].images[0].image.convert('L'))
    sec=np.array(pdf.pages[63].images[0].image.convert('RGB'),int)
    assert im.shape==(1328,1249) and sec.shape==(352,455,3)
    return im,sec

def runs(v,base=0):
    z=np.flatnonzero(v)+base
    return [(int(x[0]),int(x[-1])) for x in np.split(z,np.where(np.diff(z)>1)[0]+1) if len(x)]

def fit(u,px):
    mid=np.mean(px,axis=1)
    slope,intercept=np.polyfit(u,mid,1)
    err=max(abs(slope*u+intercept-mid))
    assert err<.55
    return [float(intercept),float(slope),float(err)]

def ticks(im):
    result=[]
    for k in (0,1):
        c=652*k
        xs=runs(im[350+3*k,72+c:575+c]<140,72+c)
        ys=runs(im[:350,79+c]<140)
        result.append(dict(x=fit(np.arange(5)*200,xs),y=fit(np.arange(300,-1,-50),ys)))
    return result

def ink(im,k,x,cut):
    top=125+3*k
    return runs(im[top:345+3*k,x]<cut,top)

def position(axis,t):return axis[0]+axis[1]*t
def ru(axis,y):return (np.array(y,dtype=float)-axis[0])/axis[1]

def section(im,axes,t,cut=140,dx=0,shared=False):
    # Weighted optical centres; envelope includes the bounding columns.
    out=[]
    for k in (0,1):
        ax=axes[k]
        coord=position(ax['x'],t)
        y_axis=ax['y']
        if shared and k:
            coord=position(axes[0]['x'],t)+652
            y_axis=[axes[0]['y'][0]+3,axes[0]['y'][1],0]
        j=int(np.floor(coord))
        cols=[ink(im,k,x,cut) for x in range(j-dx,j+dx+2)]
        good=[v for v in cols if len(v)==8-k]
        assert len(cols[dx])==len(cols[dx+1])==8-k
        z=np.array(good)
        mid=np.array(cols[dx:dx+2]).mean(axis=2)
        y=mid[0]+(coord-j)*(mid[1]-mid[0])
        out.append(dict(pixel_x=float(coord),center=ru(y_axis,y).tolist(),
                        lo=ru(y_axis,z[:,:,1].max(0)).tolist(),
                        hi=ru(y_axis,z[:,:,0].min(0)).tolist(),
                        valid=len(good),total=len(cols)))
    return out

def trace_check(im,cut=140):
    # Use a fixed origin shift determined by the frame, not by trace overlap.
    out=[]
    for x in range(171,338):
        a=ink(im,0,x,cut)
        b=ink(im,1,x+652,cut)
        if len(a)!=8 or len(b)!=7:continue
        aa=np.array(a,dtype=float);bb=np.array(b,dtype=float)-3
        u=aa.mean(1);v=bb.mean(1)
        out.append(dict(x=x,clipped=bool(aa[-1,1]>=344 or bb[-1,1]>=344),
                        neighbor=(u[1:]-v).tolist(),same=(u[:-1]-v).tolist(),
                        other=(u[2:]-v[:-1]).tolist(),
                        gap=np.maximum(aa[1:,0]-bb[:,1],bb[:,0]-aa[1:,1]).tolist()))
    def summary(rows):
        z=np.array([r['neighbor'] for r in rows]);gap=np.array([r['gap'] for r in rows])
        return dict(n=len(rows),max_abs=np.max(abs(z),axis=0).tolist(),
                    rms=np.sqrt((z*z).mean(0)).tolist(),disjoint=(gap>0).sum(0).tolist(),
                    rms_six={k:float(np.mean(np.array([r[k][:6] for r in rows])**2)**.5)
                          for k in ('neighbor','same','other')})
    return dict(rows=out,all=summary(out),uncut=summary([r for r in out if not r['clipped']]),
                late=summary([r for r in out if r['x']>=315]))

def sec_summary(im):
    # Transverse widths integrate the local areas even on near-vertical edges.
    r,g,b=im.transpose(2,0,1)
    ax=fit(np.arange(450,-1,-50),runs((r[:,67]<160)&(g[:,67]<160)&(b[:,67]<160))[:10])
    result=[]
    for cut in (10,20,40):
        green=(g-b>cut)&(g>r)
        blue=(b-r>cut)&(b>g)
        top=[int(np.min(np.where(v[:280,290:350])[0])) for v in (green,blue)]
        high=ru(ax,top)
        areas=[]
        for mask in (green,blue):
            # two limbs or a single joined tip. Missing rows interpolated.
            widths=[]
            for j in range(50,279):
                group=runs(mask[j,288:390],288)
                if not group:continue
                if len(group)==1 and j>=110 and mask is green:continue
                a,h=group[0],group[-1]
                widths.append([j,(a[1]+a[0])/2,(h[1]+h[0])/2,a[0],h[1],a[1],h[0]])
            z=np.array(widths)
            assert z[0,0]<130 and z[-1,0]==278
            def rows(a,h,joined=False):
                w=np.maximum(0,z[:,h]-z[:,a])
                if joined:w=np.where(w>0,w,(z[:,4]-z[:,3])*.5)
                return np.interp(np.arange(50,279),z[:,0],w,left=0)
            areas.append(dict(mid=rows(1,2,True),outer=rows(3,4),inner=rows(5,6),gaps=int(279-z[0,0]-len(z))))
        totals={}
        for bot in (250,264,274,278):
            u,v=[{k:float(a[k][:bot-49].sum()) for k in ('mid','outer','inner')} for a in areas]
            totals[str(bot)]=dict(ratio=v['mid']/u['mid'],area=[u,v],
                                  stroke_range=[v['inner']/u['outer'],v['outer']/u['inner']])
        result.append(dict(cut=cut,top=top,peak=high.tolist(),height_ratio=float(high[1]/high[0]),
                  missing_rows=[v['gaps'] for v in areas],area=totals))
    intervals={}
    for p in (0,2,4,8):
        w=p+1
        lo,hi=zip(*[( (ax[0]-t['top'][1]-2*w)/(ax[0]-t['top'][0]+2*w),
                     (ax[0]-t['top'][1]+2*w)/(ax[0]-t['top'][0]-2*w)) for t in result])
        intervals[str(p)]=[min(lo),max(hi)]
    return dict(y=ax,profiles=result,height_ranges=intervals,bulk_fluorescence_ratio=2716/3140)
