"""DichroCompare example only, not a VHH measurement."""
import numpy as np,json,hashlib,sys
from pathlib import Path
from itertools import combinations
from rank_test import ranktest
root=Path(__file__).resolve().parent
weights=np.array([-2,-9,18,-7])/18
def read(p):
 s=Path(p).read_bytes().rstrip(b'\n')
 assert hashlib.sha1(b'blob '+str(len(s)).encode()+bytes(1)+s).hexdigest()=='e58996659eb89774cd8b443c4e887dafcac9a477'
 meta={};batches=[];run={};tags=[]
 for line in s.decode('utf8').splitlines():
    if line.startswith('@!'):
        k,v=line[2:].split(':',1);meta[k]=v
    elif line.startswith('>'):
        key=line[1:];assert key not in run
        run[key]={}
    elif line.startswith('@>ACTIVE:'):assert list(run)==json.loads(line.split(':',1)[1])
    elif line.startswith('#Batch END'):
        assert len(run)==10
        tags.append(line.split()[-1]);batches.append(list(run.values()));run={}
    elif '\t' in line:
        x,y=line.split('\t');run[key][int(x)]=float(y)
 assert len(batches)==12
 bg=json.loads(meta['BUFFEROBJ']);x=np.arange(203,251)
 obs=[];blank=[]
 for i,grp in enumerate(batches):
    z=bg[str(i+1)]
    assert z['unit']=='mach' and len(z['wl'])==10 and all(a==z['wl'][0] for a in z['wl'])
    assert np.max(abs(np.mean(z['cd'],0)-z['mean']))<1e-9
    lookup=dict(zip(z['wl'][0],z['mean']))
    blank.append([lookup[int(l)] for l in x])
    obs.append([[scan[int(l)] for l in x] for scan in grp])
 return x,np.array(obs),np.array(blank),tags
def summary(x,y,b,tags,quick=False):
 rows=[];z=y-b[:,None,:];inds=[2,25,31,47]
 for i,label in enumerate(tags):
    k=z[i][:,inds]@weights;k0=y[i][:,inds]@weights
    assert np.ptp(k-k0)<1e-9
    d=dict(group=label,corrected=k.tolist(),raw=k0.tolist(),n_positive=int(sum(k>0)),mean=float(k.mean()),sd=float(k.std(ddof=1)))
    if not quick:
        v=[]
        for ids in combinations(range(10),3):
            t=z[i,list(ids),:].T
            v.append(ranktest(x,np.repeat(t[:,:,None],2,2))['eps'])
        d.update(ntriples=len(v),q=np.quantile(v,[0,.5,1]).tolist())
    rows.append(d)
 return dict(groups=rows,distinct_backgrounds=len(np.unique(b,axis=0)),contrast_mixed=sum(0<g['n_positive']<10 for g in rows),
         raw_mixed=sum(min(g['raw'])<0<max(g['raw']) for g in rows))
if __name__=='__main__':
 r=summary(*read(sys.argv[1]),quick='--quick' in sys.argv)
 for a in r['groups']:
    print(a['group'],round(a['mean'],4),round(a['sd'],4),a['n_positive'],[round(t,4) for t in a.get('q',[])])
 print('Corrected and raw mixed',r['contrast_mixed'],r['raw_mixed'],r['distinct_backgrounds'])
 target=root/'demo_stats.json'
 if '--save' in sys.argv:target.write_text(json.dumps(r,indent=2)+'\n',encoding='utf8')
 elif '--quick' not in sys.argv:
    ref=json.loads(target.read_text())
    for a,b in zip(r['groups'],ref['groups']):
        for k in ['corrected','raw','q']:assert np.allclose(a[k],b[k],atol=1e-6)
