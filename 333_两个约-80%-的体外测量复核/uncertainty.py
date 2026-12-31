"""Alternative scales and pooled graphical checks."""
import numpy as np
from models import LABEL,IDEAL,slacks,rect,split,horizontal,vertical,summary,slope_set
from panels import section,ink,ru

def gain_interval(u,v,q,labels=LABEL,origin=False,curve=True):
    # B-axis responses are multiplied by unknown c; horizontal scale q fixed.
    # Equal abscissas need equal responses. At ties impose pairwise overlap;
    # include all tied copies in every nondegenerate chord.
    x=np.r_[labels,q*labels[:-1]]
    w=np.vstack([u,v]);m=np.r_[np.zeros(len(u)),np.ones(len(v))]
    if origin:
        x=np.r_[0.,x];m=np.r_[0.,m];w=np.vstack([[0.,0.],w])
    idx=np.argsort(x)
    x=np.round(x[idx],13);w=w[idx];m=m[idx]
    i,j=np.where(x[:,None]<=x[None,:])
    def slack(c):
        l,h=(w*(1+(c-1)*m[:,None])).T
        return np.r_[h[j]-l[i],slacks(x,l,h) if curve else []]
    a=slack(0.);b=slack(1.)-a
    if (a[abs(b)<1e-10]<-1e-9).any():return None
    L=max([0.]+(-a[b>1e-10]/b[b>1e-10]).tolist())
    H=min([float('inf')]+(-a[b< -1e-10]/b[b< -1e-10]).tolist())
    if L>H+1e-9 or H<1e-10:return None
    return [float(L),float(H) if np.isfinite(H) else None]

def covers(iv,value):
    return iv is not None and iv[0]<=value+1e-9 and (iv[1] is None or iv[1]>=value-1e-9)

def intersect(rows):
    w=rows[0]
    for z in rows[1:]:
        w=split([(max(a,c),min(b,d)) for a,b in w for c,d in z
                 if min(b,d)>max(a,c)+1e-10])
    return w

def pooled(im,ax,series,p):
    data=[]
    for line in series:
        if line['clipped']:continue
        x=line['x']
        u,v=[ru(ax[k]['y'],np.array(ink(im,k,x+652*k,140))[:,::-1])+
             np.array([-p,p])/abs(ax[k]['y'][1]) for k in (0,1)]
        data.append(dict(x=x,region='first' if x<289 else 'top' if x<306 else 'turn' if x<315 else 'tail',
             c80=gain_interval(u,v,.8),c80_origin=gain_interval(u,v,.8,origin=True),
             c50_origin=gain_interval(u,v,.5,origin=True),
             span=horizontal(u,v),half=covers(gain_interval(u,v,.5),1),
             half_origin=covers(gain_interval(u,v,.5,origin=True),1),
             h80=covers(gain_interval(u,v,.8),1),gain=slope_set(u[:-1],v,False) is not None,
             vertical80=bool(np.all((.8*u[:-1,1]>=v[:,0])&(.8*u[:-1,0]<=v[:,1])))))
    def summarize(f):
        z=[q for q in data if f(q)]
        def gains(key):
            iv=[r[key] for r in z if r[key] is not None]
            return dict(n=len(iv),span=intersect([[v] for v in iv]) if len(iv)==len(z) else [])
        return dict(n=len(z),joint=intersect([r['span'] for r in z]),
                    by_gain={k:gains(k) for k in ('c80','c80_origin','c50_origin')},
                    **{k:sum(bool(r[k]) for r in z) for k in ('half','half_origin','h80','gain','vertical80')})
    return dict(rows=data,all=summarize(lambda r:True),**{k:summarize(lambda r:r['region']==k)
                for k in ['first','top','turn','tail']})

def scale(im,ax,s,sec,p):
    u,v=rect(s,ax,p)
    base=summary(u,v)
    alt={}
    for c in (80,140,200):
        aux=section(im,ax,350,cut=c,dx=min(p,7))
        z=rect(aux,ax,p)
        alt[str(c)]=dict(valid=[v['valid']==v['total'] for v in aux],
                  concave=horizontal(*z),gain=vertical(*z)['gain'])
    base['alternate']=alt
    shared=section(im,ax,350,shared=True)
    base['shared']=horizontal(*rect(shared,ax,p))
    base['zero_common']={str(b):dict(curve=horizontal(u-b,v-b),
                            vertical=slope_set(u[:-1]-b,v-b,False)) for b in (2,4)}
    base['top_lower']=float(.6*u[0,0]+.4*u[1,0])
    base['top_upper']=float(v[0,1])
    base['height_minus_q']=float(sec['height_ranges'][str(p)][0]-base['concave'][0][1])
    base['delete_pair']=[]
    for k in range(7):
        join=[j for j in range(8) if j!=k]
        base['delete_pair'].append(horizontal(u[join],v[join[:-1]],LABEL[join]))
    base['rescale']={}
    for val in (.5,.8,sec['profiles'][1]['height_ratio'],sec['profiles'][1]['area']['278']['ratio'],1.):
        base['rescale'][str(val)]=dict(c=gain_interval(u,v,val),
          zero=gain_interval(u,v,val,origin=True),
          order=covers(gain_interval(u,v,val,curve=False),1))
    return base
