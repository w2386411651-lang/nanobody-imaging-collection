"""Read upper searches, require robust witnesses, print the directly checkable frontier."""
from base import *
def rows(K):
 a,e,m,U,_=make(K)
 for mode in ['rho','gap','mae']:
  name=mode+str(K)
  A=m if mode=='mae'else a
  err=[0]*M if mode=='mae'else e
  cut=9*S//1000 if mode=='gap'else 0
  den=U if mode=='mae'else 9*S
  f=Path('tmp')/(mode+'lo'+str(K)+'.txt')
  lines=f.read_text().splitlines()
  assert len(lines)==K+1
  prev=-1
  high=(Path('tmp')/(name+'.txt')).read_text().splitlines()
  for b,l in enumerate(lines+[None]):
   if l:
    i,v,w=map(int,l.split(','))
    assert b==i and 0<=w<2**K and w.bit_count()<=b and v>=prev
    assert int(high[b].split(',')[1])==v
    if v==prev:w=last
    prev=v;last=w
   else:b='all';w=2**K-1
   z=[value(c,w)for c in A];n=0;maybe=0
   for i,j in itertools.combinations(range(M),2):
    x=A[i][()]-A[j][()];y=z[i]-z[j];r=err[i]+err[j]
    assert abs(x)>r
    d=min(abs(x),-sgn(x)*y)-cut
    n+=int(d>r);maybe+=int(d> -r)
   if l and n!=v:print('inconclusive',K,mode,b,w,n,maybe,v)
   assert (n==maybe if not l else n==v)
   yield [K,mode,b,n,w,w.bit_count(),' '.join(str(I[j]+1)for j in range(K)if w>>j&1)]
   if b in [0,1,5,10,K,'all']:print(K,mode,b,n,w,w.bit_count())
if __name__=='__main__':
 data=[x for K in [47,53]for x in rows(K)]
 with open('frontier.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow('K mode budget maximum mask used row_numbers_1_based'.split());w.writerows(data)
