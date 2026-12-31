"""Independent checks for graphical calibration."""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json
import numpy as np
from optical import axes,get_image,Trace
from convex import projection,feasible

def upper(x,lo):
    # Pool adjacent secants, independent of chord inequalities.
    y=np.maximum.accumulate(lo)
    v=[]
    for j in range(len(x)):
        while len(v)>=2:
            a,b=v[-2:]
            if (y[b]-y[a])*(x[j]-x[b])>=(y[j]-y[b])*(x[b]-x[a]):break
            v.pop()
        v.append(j)
    return np.interp(x,x[v],y[v])

def random_checks():
    rng=np.random.default_rng(44)
    x=np.array([10,30,50,70,90,100])
    n=128
    mid=np.sqrt(x)*15+rng.normal(size=(n,6))*3
    w=rng.uniform(0,6,(n,6))
    b=np.stack([mid-w,mid+w],axis=2)
    ctr=rng.uniform(40,160,n)
    band=np.stack([ctr-4,ctr+4],axis=1)
    aa=projection(x,b,band)
    total=0
    for k,z in enumerate(aa):
        assert feasible(x,b[k:k+1])[0]==np.all(upper(x,b[k,:,0])<=b[k,:,1]+1e-8)
        for j in np.arange(10.25,100,1.5):
            idx=np.argsort(np.r_[x,j])
            low,high=np.vstack([b[k],band[k]])[idx].T
            ok=bool(np.all(upper(np.r_[x,j][idx],low)<=high+1e-8))
            assert ok==any(a-1e-8<=j<=h+1e-8 for a,h in z)
            total+=1
    print('PASS independent convex hull checks',total)

def verify_cert(q):
    n=0
    for key,cases in q['certificates'].items():
        for model,case in cases.items():
            for t,r in case['per_time'].items():
                raw=q['rank_rows'][t]
                x=np.array(r['level']);y=np.array(r['signal'])
                slope=np.diff(y)/np.diff(x)
                start=0 if model=='extended' else 2
                assert min(slope)>=r['rate']-1e-9 and max(np.diff(slope[start:]))<1e-8
                b=np.repeat(raw['bands_B'],r['standard_counts'],axis=0)[::-1]
                c=np.repeat(raw['bands_C'],r['sample_counts'],axis=0)
                if model!='weak':
                    b[-1]=[max(c[0,0],b[-1,0]),min(c[0,1],b[-1,1])]
                e=q['comparison']['E'].copy()
                if key!='printed':e[5]=float(key)
                z=np.r_[q['comparison']['labels'],e]
                idx=np.argsort(z)
                np.testing.assert_allclose(x,z[idx])
                low,high=np.vstack([b,c[1:]])[idx].T
                np.testing.assert_allclose(low,r['low'])
                np.testing.assert_allclose(high,r['high'])
                dt=r['required_px']/1.691
                assert min(y-low)>=-dt-1e-9 and max(y-high)<=dt+1e-9
                assert len(y)==14
                n+=1
            assert abs(case['minimum_extra_pixels']-max(v['required_px'] for v in case['per_time'].values()))<1e-9
    print('PASS joint example checks',n)

def verify_order(q):
    r=q['rank_rows']['300']
    std=r['bands_B'][::-1];smp=r['bands_C'][:0:-1]
    for pad,count in zip(('0','2','4','8','10','11'),(2,8,10,48,48,96)):
        out=[]
        e=int(pad)/1.691
        for pos in combinations(range(14),6):
            a,b=0,0
            eq=[]
            y=-1e6
            for t in range(14):
                if t in pos:
                    l,h=std[a];a+=1
                else:
                    l,h=smp[b];b+=1
                    eq.insert(0,a)
                y=max(l-e,y+1e-5)
                if y>h+e:break
            else:out.append(eq)
        assert out==q['rankings']['only300'][pad]['examples']
        any_=q['rankings']['any'][pad]
        assert any_['total']==count
        assert any_==q['rankings']['top'][pad] or pad=='11'
        assert all(z in out for z in any_['examples'])
        if int(pad)<=8:assert out==any_['examples']
        for z in any_['examples']:
            for rec in q['rank_rows'].values():
                B=rec['bands_B'];C=rec['bands_C']
                def assign(bands,n):
                    for cut in combinations(range(1,n),len(bands)-1):
                        yield [v for v,a,h in zip(bands[::-1],(0,*cut),(*cut,n)) for _ in range(a,h)]
                def works(Bs,Cs):
                    ordered=[]
                    for j in range(7):
                        ordered.extend(v for k,v in zip(z[::-1],Cs[:8]) if k==j)
                        if j<6:ordered.append(Bs[j])
                    assert len(ordered)==14
                    return all(ordered[j][1]+e>=ordered[i][0]-e+(j-i)*1e-5-1e-9
                               for i,j in combinations(range(14),2))
                assert any(works(r,u) for r in assign(B,6) for u in assign(C,9))
    print('PASS strict order checks')

def verify_source(q,source):
    assert hashlib.sha256(source.read_bytes()).hexdigest()==q['source'][1]
    g=get_image(source); ax=axes(g)
    assert q['marks']=={'B':[1050,1057],'C':[290,296]}
    B,C=[Trace(g,ax,p) for p in ('B','C')]
    m=q['comparison'];D=np.array(m['D']);E=np.array(m['E'])
    assert max(abs(D-(np.array([1075,1166,1230,1281,1323,1343])-933.5)/2.175))<.6
    # The sixth centre is about 1500.3 by a separate visual read. The
    # crop seed at 1501 in optical.py is not a centre measurement.
    assert max(abs(E-(1557.5-np.array([1189,1216,1247,1299,1389,1500.3,1543,1557]))/3.85))<.2
    assert m['best']==301 and all(v['time']==301 for v in m['leave_one_out'])
    assert m['pixel_miss_350']==[6,6,6,6,5,5,4,3,0]
    for entry in m['scan']:
        t=entry['t']
        s=B.val(t)[::-1]
        gain=np.linalg.lstsq(s[:,None],D,rcond=None)[0][0]
        assert abs(gain-entry['gain'])<1e-9
        for pad,stats in entry['cases'].items():
            l,h=[y[::-1] for y in B.band(t,int(pad))]
            rad=(1+int(pad))/ax['D']['x'][1]
            a,b=stats['gain_bounds']
            assert a<=b
            g0=(a+b)/2
            assert np.all(g0*l<=D+rad) and np.all(g0*h>=D-rad)
            assert int(sum((l>D+rad)|(h<D-rad)))==stats['raw_miss']
    for t in (300,301,350):
        v=m['at'][str(t)]
        for key,s in [('direct',1.),('gain',v['gain'])]:
            r=v['models'][key]
            x=C.val(t)[1:]*s
            y=np.polyval([1.949e-6,.002551,-.016012,0],x)
            np.testing.assert_allclose(y,r['predicted'])
            assert abs(max(abs(y-E))-r['E']['maxabs'])<1e-9
    print('PASS source and scale checks')

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--inputs',type=Path,default=Path('inputs'))
    a.add_argument('--data',type=Path,default=Path('results.json'))
    opt=a.parse_args()
    q=json.loads(opt.data.read_bytes())
    verify_source(q,opt.inputs/'og14.pdf')
    verify_cert(q)
    verify_order(q)
    random_checks()
    for k,v in q['shape'].items():
        for key,z in q['certificates'].items():
            val=q['comparison']['E'][5] if key=='printed' else float(key)
            for name,kind in [('weak','held'),('extended','extended')]:
                fits=z[name]['minimum_extra_pixels']<=int(k)+1e-9
                # Exact equivalence for the reported test points, although
                # extended witnesses additionally constrain the top anchor.
                assert fits==any(a-1e-9<=val<=b+1e-9 for a,b in v[kind]),(k,key,kind)
        if int(k)<=4:
            v350=v['xy_sixth']['350']
            (a,b),(c,d),_=v350['low_three']
            l,h=v350['sample']
            assert b<l<h<c
            assert abs(10+20*(h-a)/(c-a)-v350['within'][0][1])<1e-9
    print('PASS joint projections and local bounds')
