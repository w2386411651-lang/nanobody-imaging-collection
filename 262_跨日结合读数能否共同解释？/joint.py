from analysis import *
days=[0,3,7]
def records(z,k,t,mode='core',missing=(),xmode='label'):
    v=tags(k,t)
    obs=[]
    if v not in missing or xmode!='skip':
        x=missing[v] if isinstance(missing,dict) and v in missing else 200 if v in missing else 400
        obs.append((F(x),*z[v],v))
    if k=='Ab' and t==0 and mode!='tops':
        for name,x in [('U',200),('J',100)]:
            if name in z:obs.append((F(x),*z[name],name))
    if k=='Ba' and t==0 and mode=='core'and 'D' in z:
        obs.append((F(13),*z['D'],'D'))
    if mode=='more' and k[-1]=='a':
        for name,x in [(v+'L',F('6.3')),(v+'D',F('13'))]:
            if name in z:obs.append((x,*z[name],name))
    return obs
def graph(zz,qv,p=None,mode='core',missing=(),xmode='label',td=days):
    # G[i,j] lower bounds gain[j]/gain[i].
    mat={k:{(i,j):F(int(i==j))for i,j in product(td,repeat=2)}for k in keys}
    why={k:{}for k in keys}
    for k in keys:
        for d,z in zz.items():
            pp=[(i,x*qv[k[0]][i],l,h,name)for i in td for x,l,h,name in records(z,k,i,mode,missing,xmode)]
            for i,x,l,h,n in pp:
                for j,y,u,v,r in pp:
                    # l / gain_i >=?  l_i/g_i * min(1,(y/x)^p) <= v_j/g_j
                    # g_i/g_j >= l_i/v_j * factor(x,y,p)
                    a=l*factor(x,y,p)/v
                    if a>mat[k][j,i]:
                        mat[k][j,i]=a;why[k][j,i]=[(d,n,r)]
    return mat,why
def close(A,td=days,why=None):
    c=A.copy();w={}if why is None else why.copy()
    for t in td:
        for i,j in product(td,repeat=2):
            if c[i,t]*c[t,j]>c[i,j]:
                c[i,j]=c[i,t]*c[t,j]
                w[i,j]=w.get((i,t),[])+w.get((t,j),[])
        if any(c[i,i]>1 for i in td):return None,w
    return c,w
def signedM(k,M):
    return M if signed(k)>0 else {(j,i):v for (i,j),v in M.items()}
def gen(M,td):
    # Maximum over all initial vertices; works for zero edges too.
    a={j:max(M[i,j]for i in td)for j in td}
    return {i:r/a[td[0]]for i,r in a.items()}
def solve(mat,td=days):
    assert len(td)<=3
    C={};bad=[]
    for k in keys:
        m,_=close(mat[k],td)
        if m is None:bad.append(k)
        else:C[k]=signedM(k,m)
    if bad:return 'individual','+'.join(bad),None,None
    # Product of the four signed gains must be 1 on each day.
    pairs=[(i,j)for i,j in permutations(td,2)]
    f,i,j=max((prod(C[k][i,j]for k in keys),i,j)for i,j in pairs)
    if f>1:return 'interaction',str(i)+'>'+str(j),f,None
    gains={}
    target={i:F(1)for i in td}
    for idx,k in enumerate(keys):
        A=C[k].copy()
        for i,j in pairs:
            A[i,j]=max(A[i,j],target[j]/target[i]*prod(C[l][j,i]for l in keys[idx+1:]))
        D,_=close(A,td)
        assert D is not None
        z=gen(D,td)
        gains[k]={i:z[i]**signed(k)for i in td}
        for i in td:target[i]/=z[i]
    assert all(v==1 for v in target.values())
    assert all(gains[k][j]>=v*gains[k][i]for k in keys for (i,j),v in mat[k].items())
    return 'fits','',f,gains
def qdict(mode='ratio',ab=(0,0,0,0)):
    return {g:{i:q(g,i,mode,x)for i,x in zip(days,[0,*ab[h:h+2]])}for g,h in [('A',0),('B',2)]}
