"""Rebuild summary tables. Published graphical evidence only."""
from envelope import boxes,outer
from spectra import cd,fit,raw,root
import contrast,independent_figure as fig
import itertools,numpy as np,json,sys
def bars():
    vec=np.array(raw['bars'])
    height=vec[:,0:1]-vec[:,1:]
    ctrl,applied=height[:2]
    d={}
    for name,bg in zip(('none','control_1','control_2'),([0,0,0],*height[2:])):
        mid,lo,hi=bg
        assert ctrl[1]>hi and applied[1]>hi
        ans=[(applied[0]-mid)/(ctrl[0]-mid),(applied[1]-hi)/(ctrl[2]-hi),(applied[2]-hi)/(ctrl[1]-hi)]
        ratios=[(z-h)/(u-h) for z,u,h in itertools.product(applied[1:],ctrl[1:],[lo,hi])]
        assert abs(min(ratios)-ans[1])<1e-10 and abs(max(ratios)-ans[2])<1e-10
        d[name]=list(map(float,ans))
    return dict(relative=d,graph_units=(height*12/(205.339-110.79)).tolist(),
                yield_ratio=raw['yields'][1]/raw['yields'][0])
def traces(grid=10001,method='flat'):
    X=np.linspace(0,1,grid);out={};lines={}
    for key,pts in raw['sec'].items():
        x,y=np.array(pts).T
        x=(x-x[0])/(x[-1]-x[0])
        sort=np.argsort(x,kind='stable')
        # Collapse vertical runs and tiny backward steps, reported separately below.
        xx,k,n=np.unique(x[sort],return_index=True,return_counts=True)
        z=np.add.reduceat(y[sort],k)/n
        yy=np.interp(X,xx,z)
        if method=='flat':base=np.median(yy[(X>.02)&(X<.15)])
        else:base=np.interp(X,[.075,.925],[np.median(yy[X<.15]),np.median(yy[X>.85])])
        yp=base-yy
        height=yp.max();yp=yp/height;lines[key]=yp
        apex=X[np.argmax(yp)]
        d=dict(x_fraction=float(apex),height_pt=float(height),worst_backtrack=max(0.,float(-min(np.diff(x)))))
        if key.endswith('sample'):
            sl=(X>=.45)&(X<=.54)
            width=np.ptp(X[(yp>=.5)&sl])
            d.update(fwhm=float(width),relative_area=float(np.trapezoid(yp[sl],X[sl])))
        else:
            peaks=[float(X[np.argmax(np.where((X>=l)&(X<r),yp,-np.inf))]) for l,r in [(.33,.375),(.375,.425),(.425,.47),(.55,.61)]]
            d['peaks']=peaks
        out[key]=d
    for i in ['upper','lower']:
        x=out[i+'_sample']['x_fraction']
        l,r=out[i+'_scale']['peaks'][2:]
        out[i+'_sample']['among_markers']=(x-l)/(r-l)
    for label in ['sample','scale']:
        u=lines['upper_'+label];v=lines['lower_'+label]
        out[label+'_shape']=dict(max_abs=float(np.max(abs(u-v))),rms=float(np.sqrt(((u-v)**2).mean())))
    return out
def run():
    l=np.arange(203,251)
    s,scale=cd(l)
    modes=['fixed','offset','gain','gain_offset','gain_linear']
    central=[fit(l,s,m) for m in modes]
    F=[outer(l,boxes(l,.4935),m) for m in modes]
    stress={}
    for axis in ['ticks','endpoints']:
        for key,subset in [('all',l),('even',l[l%2==0]),('odd',l[l%2==1]),('inner',l[3:-3]),('no250',l[:-1])]:
            stress[axis+'_'+key]=outer(subset,boxes(subset,.4935,axis),'gain_linear')['stroke_units']
    dense=np.arange(203,250.01,.25)
    stress['quarter_nm']=fit(dense,cd(dense)[0],'gain_linear')['stroke_units']
    stress['dx_1']=outer(l,boxes(l,.987),'gain_linear')['stroke_units']
    stress['dx_2']=outer(l,boxes(l,1.974),'gain_linear')['stroke_units']
    w=np.array(contrast.weights)/18
    C=w@s[np.array(contrast.lam)-203]/.987
    alt=fig.run(json.loads((root/'columns.json').read_text()))
    return dict(contrast=contrast.report(),center_strokes=C.tolist(),bar=bars(),
        sec=traces(),sec_linear=traces(20001,'linear'),center=central,half=F,stress=stress,
        external=alt,external_pass=sum(bool(fig.certified(v)) for v in alt.values()))
def check(a,b):
    if isinstance(b,dict):
        assert set(a)==set(b)
        for k in b:check(a[k],b[k])
    elif isinstance(b,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):check(x,y)
    elif isinstance(b,float):assert abs(a-b)<1e-5,(a,b)
    else:assert a==b
if __name__=='__main__':
    res=run()
    path=root/'results.json'
    if '--save' in sys.argv:path.write_text(json.dumps(res,indent=2)+'\n',encoding='utf8')
    else:check(res,json.loads(path.read_bytes()))
    assert res['half'][-1]['stroke_units']>.7 and res['center'][-1]['stroke_units']<1
    assert res['external_pass']==8
    print('PASS',res['bar']['relative'],res['stress'])
    for k in ('sec','sec_linear'):
        print(k,[res[k][p+'_sample'] for p in ('upper','lower')])
