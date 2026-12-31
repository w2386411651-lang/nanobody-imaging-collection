"""Independent primary check. Read the numerical files directly using only the Python standard library."""
from analysis import *
from zipfile import ZipFile
from struct import iter_unpack
from itertools import groupby
def body(file,n):
    b=file.read(n+'.npy')
    assert b[:6]==b'\x93NUMPY' and b[6]==1
    return b[10+int.from_bytes(b[8:10],'little'):]
@lru_cache(None)
def chance(n,k,h):
    return 1-comb(n-k,h)/comb(n,h)
def main():
    R={(r['sample'],int(r['id']),r['method']):r for r in read('source/coverage')}
    P=defaultdict(list)
    for q in read('source/points'):P[q['sample'],int(q['id']),q['method']].append((float(q['u']),float(q['v'])))
    N=M=0
    for s in batches:
        with ZipFile(root/f'source/events_{s}.npz')as f:
            rows=iter_unpack('<HHff',body(f,'rows'));e=body(f,'marked')
            tiles=iter_unpack('<hh',body(f,'tile'));z=iter_unpack('<ff',body(f,'xy'))
            for i,W in groupby(zip(rows,e,strict=True),lambda k:k[0][0]):
                a,b=next(tiles);X=[];Z=[];Y=[]
                for (q,t,x,y),j in W:
                    v=complex(x,y)*130
                    if j:
                        assert t<15000
                        u,w=next(z);X.append(v);Z.append(130*complex(u-.5-2*a,w-.5-2*b))
                    if t>=15000:Y.append(v)
                if len(X)<3:
                    assert (s,i)==('E',269)
                    continue
                A=sum(X)/len(X);B=sum(Z)/len(Z)
                rot=sum((u-A).conjugate()*(v-B)for u,v in zip(X,Z))
                # Rotate predictions back to the original frame instead of rotating all late rows.
                inv=rot.conjugate()/abs(rot)
                assert max(abs(A+(v-B)*inv-u)for u,v in zip(X,Z))<.004
                N+=1;M+=len(Y)
                for name in algs:
                    r=R[s,i,name];k=int(r['k']);p=[A+(complex(x,y)-B)*inv for x,y in P[s,i,name]]
                    cnt=Counter(sum(abs(u-v)<5 for v in p)for u in Y)
                    assert abs(float(r['raw_5'])-(1-cnt[0]/len(Y)))<1e-10
                    assert abs(float(r['even_5'])-fsum(n*chance(len(p),k,h)for h,n in cnt.items())/len(Y))<1e-10
            assert next(z,None)==next(tiles,None)==None
    assert (N,M)==(1776,1358356)
    print('Rebuilt all time-separated primary values from',M,'later positions.')
if __name__=='__main__':main()
