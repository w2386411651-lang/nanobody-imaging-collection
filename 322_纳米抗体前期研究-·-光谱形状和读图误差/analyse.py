"""Offline tests. See 证据与计算.md for assumptions and units."""
from pathlib import Path
from itertools import combinations
import csv,io,sys,json
import numpy as np
from boxes import boxes
from rank_test import ranktest,center,curves
from common import global_fit,witness
from verify_global import check
from verify_omissions import check_omissions
from verify_boxes import exact_window,proofs
root=Path(__file__).resolve().parent
raw=json.loads((root/'intervals.json').read_bytes())
def data(name):
    q=raw[name];return np.array(q['x']),np.array(q['B'],float)
def compare(x,B,s=None):
    hit=np.isfinite(B).all((1,2));x=x[hit];B=B[hit]
    if len(x)<5:return dict(n=len(x))
    fit=ranktest(x,B,s)
    curves(x,B,fit)
    c=center(x,B,s)
    w=fit['parts'][fit['best']]['weights']
    return dict(n=len(x),extra=fit['eps'],mid=c['eps'],weights=w)
def four(x,B):
    p=B[[list(x).index(i) for i in [205,228,234,250]]]
    w=np.array([-2,-9,18,-7])/18
    out=[]
    for a in p.transpose((1,0,2)):
        if not np.isfinite(a).all():out.append(None);continue
        v=w[:,None]*a
        out.append([float(v.min(1).sum()),float(v.max(1).sum())])
    return out
def summary():
    a=np.arange(1,20,dtype=float)
    b=np.column_stack([np.sin(a)+a,np.cos(a),2*np.sin(a)-3*np.cos(a)+7])
    assert compare(a,np.stack((b,b),axis=2))['extra']<1e-7
    b[-1,2]+=3
    assert compare(a,np.stack((b,b),axis=2))['extra']>0.01
    x=np.arange(203,251)
    v={}
    U=np.array([[exact_window(int(t),k) for k in 'NDR'] for t in x],float)
    v['union']=compare(x,U)
    mask=~np.isin(x,[233,234])
    v['omit_two']=compare(x[mask],U[mask])
    for key,t,h in [('all',x,.5),('short',x[3:-3],.5),('even',x[x%2==0],.5),('odd',x[x%2==1],.5),('broad',x,1)]:
        v[key]=compare(t,boxes(t,.987*h)/.987)
    tri=[];joint={};spans={}
    for tag in ('I-C','I-D'):
        x,B=data(tag+'_main');spans[tag]=four(x,B)
        for ids in combinations(range(5),3):
            r=compare(x,B[:,ids,:])
            tri.append(dict(panel=tag,indices='-'.join(map(str,ids)),**r))
        for k in raw:
            if not k.startswith(tag+'_'):continue
            a,z=data(k)
            fit=global_fit(a,z)
            assert abs(fit['gap'])>1e-7
            ok=fit['gap']<0
            if ok:witness(a,z,fit)
            joint[k]=dict(visible=int(np.isfinite(z[:,:,0]).sum()),total=int(z.shape[0]*5),one=ok)
    assert all(r['extra']<1e-8 for r in tri) and len(tri)==20
    assert joint['I-C_main']['one'] and not joint['I-D_main']['one']
    # Test every pair of weak readings. Any feasible pair must touch each disjoint proof.
    x,B=data('I-D_main')
    weak=np.argwhere(np.isfinite(B[:,:,0])&~np.isfinite(data('I-D_two')[1][:,:,0]))
    valid=[]
    for pair in combinations(weak,2):
        z=B.copy()
        for n,j in pair:z[n,j,:]=np.nan
        fit=global_fit(x,z)
        assert abs(fit['gap'])>1e-7
        if fit['gap']<0:
            witness(x,z,fit)
            valid.append([[int(x[n]),int(j)] for n,j in pair])
    old={k:compare(*data(k)) for k in ['old1','old2','old3']}
    arc={}
    for mode in ('main','two','three','wide','pad','widepad'):
        l,b=data('P-B_'+mode);x,c=data('P-C_'+mode);y,d=data('P-D_'+mode)
        assert np.array_equal(x,y) and np.array_equal(l,x[10:71])
        if mode=='main':
            for k in ['P-B','P-C','P-D']:spans[k]=four(*data(k+'_main'))
        result={}
        for i,name in enumerate(('E5','H11')):
            P=np.stack([b[:,i],c[10:71,i]],axis=1)
            T=np.stack([c[:,i],d[:,2],d[:,i]],axis=1)
            result[name]={'methods':compare(l,P,[(1,-1)]),
             'mix':compare(x,T,[(1,1,-1)]),'free':compare(x,T),
             'VHH_only':compare(x,T[:,[0,2]],[(1,-1)]),'other_only':compare(x,T[:,[1,2]],[(1,-1)])}
        arc[mode]=result
    demo=json.loads((root/'demo_stats.json').read_bytes())
    g=demo['groups']
    assert sum(v['ntriples'] for v in g)==1440 and min(v['q'][0] for v in g)>0
    assert sum(min(v['corrected'])<0<max(v['corrected']) for v in g)==1
    return dict(O=v,triples=tri,joint=joint,weak=len(weak),valid_pairs=valid,spans=spans,old=old,arc=arc)
def roundall(z):
    if isinstance(z,float):return round(z,7)
    if isinstance(z,dict):return {k:roundall(v) for k,v in z.items()}
    if isinstance(z,list):return [roundall(v) for v in z]
    return z
if __name__=='__main__':
    check()
    check_omissions()
    output=roundall(summary())
    print('two omissions',output['valid_pairs'])
    f=io.StringIO(newline='')
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['panel','indices','shared_nm_count','midpoint_mdeg','extra_mdeg'])
    for t in output['triples']:w.writerow([t[k] for k in ('panel','indices','n','mid','extra')])
    for filename,contents in [('results.json',json.dumps(output,allow_nan=False,indent=2)+'\n'),('triples.csv',f.getvalue())]:
        path=root/filename
        if '--save' in sys.argv:path.write_bytes(contents.encode())
        else:assert path.read_text('utf8')==contents
    print('Pass: all comparisons')
