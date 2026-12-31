"""Independent checks using training feasibility, vertex grids and order partitions."""
from fractions import Fraction as F
import csv,itertools as it,hashlib,math
from pathlib import Path
def read(file):
    with open(file+'.csv',encoding='utf8',newline='')as f:return list(csv.DictReader(f))
def close(x,y):
    assert abs(float(x)-float(y))<1e-7,(x,y)
def fetch(d):
    return {d.upper()+r['row']:tuple(None if r[k]=='ND' else F(r[k]) for k in ['tm','cd_percent','activity_percent','tm_plusminus']) for r in read('source/'+d)}
full={**fetch('a'),**fetch('b')}
assert full['A1']==full['B6']
A=[i for i in full if i.startswith('A') and None not in full[i]]
B=[i for i in full if i.startswith('B') and None not in full[i] and i!='B6']
def pre(x,y,k,r=None):
    return ('T' not in k or (r[x]<=r[y] if r else full[x][0]<=full[y][0])) and ('S' not in k or full[x][1]<=full[y][1])
Y={i:r[2] for i,r in full.items()}
def model(tr,te,k,r=None):
    # Fit by finding the first feasible radius on the exact half-tenth grid.
    def lower(x,d):
        return max([F(0)]+[Y[i]-d for i in tr if pre(i,x,k,r)])
    def upper(x,d):
        return min([F(100)]+[Y[i]+d for i in tr if pre(x,i,k,r)])
    lo=-1;hi=2000
    while hi-lo>1:
        m=(lo+hi)//2;d=F(m,20)
        if all(lower(i,d)<=Y[i]+d for i in tr):hi=m
        else:lo=m
    e=F(hi,20)
    return e,[(lower(i,e),upper(i,e))for i in te]
def mae(te,g):
    return sum(abs(Y[i]-x) for i,x in zip(te,g))/len(te)
def vertices():
    opt={z['method']:z for z in read('optimal') if z['split']=='AB'and z['cap']=='100'}
    for k in ['K','T','S','TS']:
        e,band=model(A,B,k)
        close(e,opt[k]['radius'])
        knots=set(Y[i]for i in B)|set(sum((list(h)for h in band),[]))
        losses=[]
        for v in it.product(*[[s for s in knots if a<=s<=b] for a,b in band]):
            if all(not pre(i,j,k) or v[l]<=v[h] for l,i in enumerate(B)for h,j in enumerate(B)):
                losses.append(mae(B,v))
        close(min(losses),opt[k]['best_mae'])
        close(max(losses),opt[k]['worst_mae'])
    print('Verified all forward MAE endpoints on vertex grids.')
def splits():
    ids=A+B
    records=read('partitions')
    assert len(records)==495
    for row,te in zip(records,it.combinations(ids,4)):
        tr=[i for i in ids if i not in te]
        for k in ['T','TS','S']:
            vv=model(tr,te,k)[1]
            close(mae(te,[(x+y)/2 for x,y in vv]),row[k])
            if k=='TS':
                projected=[sorted((x,y,full[i][1]))[1]for (x,y),i in zip(vv,te)]
                close(mae(te,projected),row['project'])
        close(mae(te,[full[i][1]for i in te]),row['copy'])
    print('Verified 495 overlapping splits by feasibility bisection.')
def priority(nodes,tag):
    # Enumerate ordered partitions directly, with a 0.001-degree gap
    # between strict levels (all interval endpoints on the 0.05-degree grid).
    rng=[]
    for i in nodes:
        q=full[i];z=int(1000*q[0])
        p=int(1000*q[3])*int(tag in ('pm','both'))+50*int(tag in ('round','both'))
        rng.append((z-p,z+p))
    result=[]
    for ranks in it.product(range(len(nodes)),repeat=len(nodes)):
        n=max(ranks)+1
        if len(set(ranks))!=n:continue
        t=-10**7
        for j in range(n):
            idx=[h for h in range(len(nodes)) if ranks[h]==j]
            t=max([t+1]+[rng[h][0]for h in idx])
            if t>min(rng[h][1]for h in idx):break
        else:result.append(dict(zip(nodes,ranks)))
    return result
def orders():
    from collections import Counter
    y=B+['B5','B7']
    allrows=read('uncertainty')
    for tag in ['printed','round','pm','both']:
        ctr=Counter()
        g=priority(['A4','A8','B2','A1','A10'],tag)
        h=priority(['A5','B7'],tag)
        for a,b in it.product(g,h):
            rank={k:int(v[0]*1000)for k,v in full.items() if v[0]!=None}
            rank.update({i:79000+v for i,v in a.items()})
            rank.update({i:82000+v for i,v in b.items()})
            p={}
            for k in ['T','TS']:
                e,r=model(A,y,k,rank)
                p[k]=[(l+t)/2 for l,t in r]
            c=[full[i][1] for i in y]
            u=mae(B,p['T']);v=mae(B,p['TS'])
            lo=(4*(v-mae(B,c))-sum(abs(x-z)for x,z in zip(p['TS'][4:],c[4:])))/6
            ctr[round(float(u),6),round(float(v),6),round(float(lo),6)]+=1
        expected=Counter(tuple(round(float(z[k]),6)for k in ['T','TS','TS_copy_min']) for z in allrows if z['scenario']==tag)
        assert ctr==expected,(tag,len(ctr),len(expected))
    print('Checked weak orders by direct rank assignment.')
def joint():
    # A concrete allowed change of order. Vary both missing outcomes jointly.
    for row in read('examples'):
        cap=F(row['cap']);z=row['box']=='rounded'
        tr={i:list(full[i])for i in A}
        tr['A5'][0]=F('82.2')
        for key in ('A4','A5','A8','A10'):
            tr[key][2]=F(row['y_'+key])
        te={i:list(full[i])for i in B+['B5','B7']}
        te['B7'][0]=F('82.4')
        for j,(i,x)in enumerate(te.items()):
            if z:x[1]+=F(1,20)*(1 if j in [1,2,3]else -1)
            if x[2] is None:x[2]=F(100)
        e=max(x[2]-y[2]for x in tr.values() for y in tr.values()if x[0]<=y[0] and x[1]<=y[1])/2
        def middle(x):
            L=max([F(0)]+[y[2]-e for y in tr.values()if y[0]<=x[0] and y[1]<=x[1]])
            H=min([cap]+[y[2]+e for y in tr.values()if y[0]>=x[0] and y[1]>=x[1]])
            return (L+H)/2
        close(sum(abs(middle(x)-x[2])for x in te.values())/6,row['mae_TS'])
        close(sum(abs(x[1]-x[2])for x in te.values())/6,row['mae_copy'])
    for row in read('boundary'):
        p=F('102.65' if row['box']=='rounded' else '103.9')
        close((p-F(row['cap']))/12,row['guaranteed_difference'])
    print('Verified attainable examples and both exact boundary curves.')
if __name__=='__main__':
    vertices()
    splits()
    orders()
    joint()
    for line in Path('source/frozen.md').read_text(encoding='utf8').splitlines():
        if line.startswith('    '):
            key,name=line.strip().split('  ',1)
            assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==key,name
    print('PASS. Frozen inputs and result tables match.')
