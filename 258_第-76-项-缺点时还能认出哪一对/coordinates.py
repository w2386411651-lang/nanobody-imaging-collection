from analysis import *
import numpy as np
indices=[(64,68,73,71,75),(81,85,90,88,92),(98,102,107,105,109),(13,17,22,20,24),(30,34,39,37,42),(45,49,54,52,58)]
def objects(s):
    with np.load(root/f'source/events_{s}.npz',allow_pickle=False)as d:
        r=d['rows'];m=d['marked'];ix=d['tile'];z=d['xy']
    groups,start,n=np.unique(r['id'],return_index=True,return_counts=True)
    assert np.all(r['id'][1:]>=r['id'][:-1])
    p=0
    for j,(q,b,N)in enumerate(zip(groups,start,n)):
        v=r[b:b+N];X=np.column_stack([v[k] for k in ('x','y')]).astype(float)*130
        f=v['frame'].astype(int);early=m[b:b+N]
        assert not np.any(early&(f>=15000))
        Z=(z[p:p+sum(early)].astype(float)-.5-2*ix[j])*130
        p+=len(Z)
        yield int(q),f,X,early,Z
    assert p==len(z)
def transform(X,Y):
    A=X.mean(axis=0);B=Y.mean(axis=0)
    x,y=(X-A).T;u,v=(Y-B).T
    re=(x*u+y*v).sum();im=(x*v-y*u).sum();scale=hypot(re,im)
    if len(X)<3 or scale==0:return None
    mat=np.array([[re,im],[-im,re]])/scale
    err=(X-A)@mat+B-Y
    dev=np.sqrt((err*err).sum(axis=1))
    return A,B,mat,dev
def recover(s):
    for i,f,X,e,Z in objects(s):
        a=transform(X[e],Z)
        if a is None:yield i,f,X,e,Z,None,None;continue
        A,B,M,d=a
        yield i,f,X,e,Z,a,(X-A)@M+B
def inspect(s):
    V=[]
    for i,f,X,e,Z,a,Y in recover(s):
        ok=False
        tf=(f>=15000);g=~tf&~e
        if a is None:mx=rms=c=t=''
        else:
            A,B,M,d=a
            mx=float(d.max());rms=float(np.sqrt(np.mean(d*d)));c,t=map(float,M[0])
            ok=mx<.05 and tf.any()
        V.append([s,i,len(f),len(Z),int(tf.sum()),int(g.sum()),int(f[e].max()),int(f[tf].min())if tf.any()else '',int(f.max()),c,t,rms,mx,int(ok)])
    return V
def main():
    rows=[]
    for s in batches:
        V=inspect(s)
        print(s,len(V),*[sum(q[j] for q in V)for j in [3,4,5,13]],max(q[-2] or 0 for q in V),flush=True)
        rows.extend(V)
    write('source/registration','sample id n early late unused last_input first_late last_seen cos sin rms max_error eligible',rows)
if __name__=='__main__':main()
