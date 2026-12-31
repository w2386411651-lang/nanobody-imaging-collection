"""Separate data-only workbook check for decimal identities and the key pair certificates."""
from pathlib import Path
import sys
sys.path.insert(0,'../../.research-deps')
from openpyxl import load_workbook
from itertools import permutations,product
from math import sqrt
from scipy.optimize import linprog
from reader import dump,get
def raw(k):return load_workbook(next(Path('source').glob('*_'+k+'_*xlsx')),data_only=True,read_only=False)
def main():
 q=raw('14889');n=0;err=0;sd=[]
 anchors=[[.568,.246,.788,.326,.149,.568,.952,.538],[.489,.269,.756,.196,.842,.753,.146,.743,.478,.997,.885,.496]]
 for s in 'bcefg':
  t=q['Figure 1'+s]
  for c in (3,6,9):
   values=anchors[int(s not in 'bc')]if s!='b'or c==3 else [0]*8
   for j,r in enumerate(values,4):
    a,b,y=(t.cell(j,v).value for v in range(c,c+3))
    err=max(err,abs(y-(a+b)/2-r))
    sd.append(abs(a-b)/sqrt(2)<sqrt((a-b)**2/4+r*r/3))
    n+=1
 assert n==156 and err<1e-10
 result={'KOR':dict(rows=n,maxerr=err,sd_increased=sum(sd))}
 # No shared elimination code. LP in (s, b, scaled amplitudes), fixed E only.
 def full(k,title,xcol,first,start,stop,sign,h,d,H):
  book=raw(k);ws=book[title]
  val={i:[sign*ws.cell(i,j).value for j in range(first,first+3)]for i in range(start,stop+1)}
  zero=val[start] if H else None
  D=max(map(max,val.values()))-min(map(min,val.values()))
  if H:val.pop(start)
  g=100 if H else 40
  z={i:(g/ws.cell(i,xcol).value)**h for i in val}
  def fits(M):
   # multiply response band by s+z, use w=b*s+amplitude*s.
   # w <= u*(s+z)-b*z and w >= l*(s+z)-b*z.
   from numpy import eye
   Y=eye(6);A=[];B=[]
   b=sum(zero)/(3*D) if H else None
   for i,y in val.items():
    for l,j in enumerate(M.get(i,(0,1,2))):
     a=y[j]/D-d;u=a+2*d
     A.extend([a*Y[0]-z[i]*Y[1]-Y[l+2],Y[l+2]+z[i]*Y[1]-u*Y[0]])
     B.extend([-a*z[i],u*z[i]])
   if H:
    for i,j in permutations(range(3),2):
     A.append(Y[i+2]-H*Y[j+2]+(H-1)*b*Y[0]);B.append(0.)
   # w exceeds b*s automatically for these data by inspection of the fitted bounds, check a posteriori.
   A.append(Y[5]-Y[0]);B.append(0.)
   r=linprog(-Y[5],A,B,bounds=[(0,None),(b,b),*[(None,None)]*3,(0,1)],method='highs')
   assert r.status in (0,2)
   if r.status==2:return False
   s,b,*w=r.x
   assert s>1e-8 and min(w[:3])>b*s
   return True
  if H:
   f=[fits({33:i,37:j})for i,j in product(permutations(range(3)),repeat=2)]
   assert sum(f)==2
  else:
   f=[fits({2:i})for i in permutations(range(3))]
   assert f==[True,False,True,False,False,False]
  return dict(cases=len(f),passed=sum(f),width=d*D)
 result['T32']=full('10706','Figure2g-j',7,14,31,37,-1,1,.17,2.5)
 result['P3_9']=full('9222','Fig 2D PV3 ELISA',1,26,2,11,1,2,.17,None)
 print(result)
 dump('independent',result)
if __name__=='__main__':main()
