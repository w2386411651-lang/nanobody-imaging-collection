"""Independent tests of the argument, not just equality to frozen output files."""
from analysis import *
from panels import visible,paper,coords,interval,studies
from partitions import partitions,batches,shortcut
from hashlib import sha256
def eq(x,y):assert abs(float(x)-float(y))<1e-8,(x,y)
def metadata():
    ref=read('source/baseline')
    for r in read('hierarchy'):
        if r['sample']=='archive' and r['first']=='M':
            z=next(s for s in ref if s['weight']==r['weight']and s['style']==('all'if r['mode']=='free'else 'MP_block'))
            for k in ['gain','V','M','P','R','Mmin','Mmax']:eq(r[k],z[k])
        eq(sum(float(r[k])for k in 'VMPR'),r['gain'])
        if r['first']=='P':eq(r['Mmin'],0);eq(r['Mmax'],0)
    facts=[]
    for tag in ['cd','dye']:
        d=part(scope(tag));h,c=codes(d,'P')
        for t,o in enumerate(d['r']):
            for v,p,r in product([0,1],repeat=3):
                ids=[i for i,k in enumerate(d['paper'])if k=='D04']
                chosen=[d['v'][v][k]for k,i in enumerate(o[p])if i in ids]
                res=[]
                for sel in [0,1]:
                    # identify within-cell ordinal in the local branch, then locate it in mixed order
                    y={}
                    for i in ids:
                        j=[x for x in o[r] if c[x]==c[i]].index(i)
                        k=[l for l,x in enumerate([u for u in o[sel]if u in ids]) if c[x]==c[i]][j]
                        y[i]=chosen[k]
                    res.append(y)
                a,b=res;changed=[i for i in ids if a[i]!=b[i]]
                assert len(changed)==3 and all(max(a[i],b[i])<=d['Y'][i] for i in changed)
                assert sum(a[i]-b[i]for i in changed)==0
                facts.append([tag,t,v,p,r,len(changed),sum(abs(a[i]-d['Y'][i])-abs(b[i]-d['Y'][i])for i in changed)])
    write('zero','sample tie V P R changed net',facts)
def combinations_check():
    d=part(E);cell=indexed(d['paper']);fast,den=shortcut(d,cell)
    z=list(partitions(9,4));assert len(set(z))==len(z)==(4**9-4*3**9+6*2**9-4)//24
    for q in z[::157]+[z[-1]]:
        h=[q[i]for i in cell]
        expected=fast(batches(q));obs=[0]*4
        for o in d['r']:
            for j,v in enumerate(zip(*score(d,h,cell,o))):
                for seq,s in effects(v):
                    obs[2*j]+=s[1]
                    if abs(seq.index(1)-seq.index(2))==1:obs[2*j+1]+=s[1]
        assert tuple(obs)==expected
    for r in read('partition'):
        tab=next(u for u in read('hierarchy')if u['sample']==r['sample']and u['mode']==r['mode']and u['weight']==r['weight']and u['first']=='M')
        eq(tab['M'],r['observed'])
    for z in read('global_bounds'):
        if z['VPR']=='avg':
            cert=next(v for v in read('ceilings')if v['weight']==z['weight']and v['omit']=='all'and v['min_size']=='1')
            eq(z['any_max'],cert['ceiling'])
        assert float(z['relaxed_min'])<=float(z['any_min'])<=float(z['binary_min'])<=0
        assert float(z['relaxed_max'])>=float(z['any_max'])>=float(z['binary_max'])>=0
def readout():
    for r in read('mixture'):
        s=r['range'];d=paper if int(r['n'])==9 else visible
        T=[(F(x['early']),F(x['final']),*[interval(coords[k,x['row118']],s)for k in 'BC'])for x in d]
        def contrast(e=F(0)):
            # Evaluate a linear spline at every vertex and internal knot.
            v=[]
            for a,b,B,C in T:
                l=min(B[0],C[0])-e;h=max(B[1],C[1])+e
                pts=[l,h]+[u for u in [a,b]if l<=u<=h]
                g=[abs(a-x)-abs(b-x)for x in pts]
                v.append((min(g),max(g)))
            return tuple(sum(k)/len(v)for k in zip(*v))
        l,h=contrast();eq(l,r['low']);eq(h,r['high'])
        eq(contrast(F(r['extra_radius']))[0],0)
        assert int(r['positive'])==int(r['choices'])
        assert int(r['choices'])==2**len(T)
        assert len(T)==len(set(q['row118']for q in d))
        y=next(t for t in read('agreement')if t['range']==s)
        rev=sum((b[1]<u[0]and c[0]>v[1])or (b[0]>u[1]and c[1]<v[0])for (_,_,b,c),(_,_,u,v) in combinations(T,2))
        assert rev==int(y['reversed'])>0
if __name__=='__main__':
    metadata();combinations_check();readout()
    print('Independent numerical checks passed.')
    f=root/'source/frozen.md'
    if f.exists():
        items=[line.strip().split('  ')for line in f.read_text(encoding='utf8').splitlines()if line.startswith('    ')]
        assert len(items)>=22
        for code,path in items:assert sha256((root/path).read_bytes()).hexdigest()==code,path
        print(len(items),'files match the stored hashes.')
