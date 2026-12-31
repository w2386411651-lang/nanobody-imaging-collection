"""Optional import from older local reference tables and public member files."""
from analysis import *
from hashlib import sha256
def prepare():
    D='../nanobody_pore_20261231/'
    E='../nanobody_reference_20261231/pore/'
    members=[r for r in read(D+'source/members') if r['filename'].endswith('.csv')]
    out('source/members',members)
    K={(r['method'],int(r['source_row'])):r for r in read(E+'observations')}
    R=[]
    for a in algs:
        L=[r for r in read(D+'source/angles') if r['method']==a]
        Z=[]
        for j in range(1,13):
            m,=[r for r in members if r['filename'].endswith('/'+a.lower()+'/avg_locs_all_'+str(j)+'.csv')]
            p=root/D/'tmp'/(m['i']+'.csv')
            assert sha256(p.read_bytes()).hexdigest()==m['sha256']
            with p.open() as h: x=list(csv.reader(h))
            assert len(x)==len(L)
            for l,r in zip(L,x):
                assert r[-1]==l['pore']
                g=round(degrees(atan2(float(r[1]),float(r[0])))%360*1e6)%360000000+1
                assert g*(1 if float(r[2])<=0 else -1)==int(l['it'+str(j)])
            if Z:assert [r[3:]for r in Z[0]]==[r[3:]for r in x]
            Z.append(x)
        for i,l in enumerate(L):
            k=a,int(l['source_row'])
            if k not in K:continue
            r=K[k];assert l['pore']==r[a]
            V=[r['GA'],r['G5M'],a,k[1]]
            for j,T in enumerate(Z,1):
                s=int(r['s'+str(j)])
                assert (s>8)==(float(T[i][2])>0),(s,T[i])
                V+=T[i][:2]+[s]
            R.append(V)
    assert len(R)==len(K)==23066
    write('source/epochs','GA G5M method id '+' '.join(c+str(i)for i in range(1,13)for c in 'xys'),R)
if __name__=='__main__':prepare()
