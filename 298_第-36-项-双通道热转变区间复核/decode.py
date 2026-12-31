"""Independent decoder. Only sparse.json is needed. Uses Python standard library."""
import json,sys,csv
from decimal import Decimal as D,getcontext
getcontext().prec=66
K=D('273.15');Z=D(0);ONE=D(1)
def proof(rec,side):
 t,H,L,U,d=(rec[k]for k in ('t','H','left','right','tol'))
 n=rec['n']; vals={(j,i):(x,v)for j,i,x,v in rec['points']}
 def basis(x):
  p=(x-L)/(U-L)
  b=1/(1+(H*(t-x)/(x+K)/(t+K)).exp())
  return ((1-b)*(1-p),(1-b)*p,b*(1-p),b*p),1-b,b
 lo=basis(U)[1];hi=basis(L)[1]
 def row(j):
  a=[Z]*9
  if j==-1:a[8]=-ONE;return a,-lo
  if j==-2:a[8]=ONE;return a,hi
  if j>=6*n:
   z=j-6*n;assert z<8
   a[z]=-ONE
   a[8]=D('1e-7')*(1 if z%4>=2 else -1)
   return a,(-D('1e-7') if z%4<2 else Z)
  tag=(j//(2*n),j%n);ch=tag[0]
  x,v=vals[tag];B,g,h=basis(x)
  s=1 if (j//n)%2 else -1
  if ch==0:
   for k in range(4):a[k]=-s*v*(1+s*d)*B[k];a[k+4]=s*B[k]
   return a,Z
  for k in range(4):a[4*(ch-1)+k]=s*B[k]
  a[8]=s*v*(1+s*d)*(g-h)
  return a,s*v*(1+s*d)*g
 # If the objective combination leaves small residuals, bound these using stored intensities.
 caps=[None]*8
 for (ch,i),(x,v) in vals.items():
  if ch:
   for k,c in enumerate(basis(x)[0]):
    j=4*(ch-1)+k
    if c>0:
     cap=v*(1+d)/c
     if caps[j] is None or caps[j]>cap:caps[j]=cap
 rows=rec['weights'][side]
 assert 0<len(rows)<=9
 b=Z;A=[Z]*9
 for j,w in rows.items():
  assert w>0
  u,v=row(int(j))
  A=[x+w*y for x,y in zip(A,u)]
  b+=w*v
 pads=Z
 for j in range(8):
  if A[j]<0:
   assert caps[j] is not None,(rec['id'],j)
   pads+=-A[j]*caps[j]
 assert A[-1]*(1 if side==0 else -1)>0
 w=max(lo,min(hi,(b+pads+D('1e-32'))/A[-1]))
 T=1/(1/(t+K)+(w.ln()-(1-w).ln())/H)-K
 return max(L,min(U,T)),pads
def main():
 r=json.load(open('sparse.json',encoding='utf8'),parse_float=D)
 with open('decoded.csv','w',encoding='utf-8-sig',newline='') as f:
  wr=csv.writer(f,lineterminator='\n')
  wr.writerow(['id','lower','upper','width','max_pad'])
  for a in r:
   lo,u=proof(a,0);hi,v=proof(a,1)
   assert lo<=hi
   wr.writerow([a['id'],lo,hi,hi-lo,max(u,v)])
 print('Recomputed',len(r),'outer intervals from stored constraints and weights.')
if __name__=='__main__':main()
