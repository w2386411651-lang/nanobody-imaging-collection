from compute import *
from decimal import Decimal,localcontext
def sig(t):
 if t==0:return '0'
 with localcontext()as c:
  c.prec=70
  v=Decimal(t.numerator)/Decimal(t.denominator)
  n=7-v.adjusted()
  return str(round(t,n))
def conversion(data,xround,yround):
 return {k:[[sig(F(x)/F(vals[1][0]))if xround else x,i,
             [str(round(F(z),3))if yround else z for z in pair]]
             for x,i,pair in vals]for k,vals in data.items()}
def cmp(p,rows):
 out=[];d=F(1,20);guard=F(1001,1000)
 for l,u,r,t in group(rows,'affine'):
  if t>(d,0)or l==u:continue
  L=l*guard;U=u/guard if u else 2*L
  if L<U:
   x=(L+U)/2
   out.append((near(p,d,x),x,L,U))
 return [[str(e)for e in min(lst)]if lst else None for lst in ([z for z in out if z[1]<1],[z for z in out if z[1]>1])]
def overlap2(p,rows,m):
 # Require the clipped cell to intersect the closed coverage band.
 L=max(2*b.x[1]/a.x[-1]for a,b in p);U=min(b.x[-1]/(2*a.x[1])for a,b in p)
 assert all(c.x[-1]>=2*c.x[1]for pair in p for c in pair)and L<=U
 return min(t for l,u,r,t in group(rows,m)if (L<=l<=U if l==u else l<U and (u is None or u>L)))
def main():
 assert __debug__
 data=load()[0];out=[];rob={}
 for x,y in [(False,False),(True,False),(False,True),(True,True)]:
  d=conversion(data,x,y)
  for k in ORDER:
   p=blocks(d,k);rows=profile(p)
   for m in ('affine','bounded'):
    s=summary(rows,m,p)
    out.append(dict(group=k,x8=int(x),y3=int(y),model=m,best=percent(F(s['joint'][0])),overlap2=percent(overlap2(p,rows,m)[0]),overlap2_attained=int(not overlap2(p,rows,m)[1]),null=percent(F(s['null'][0])),at_best=show(s['best']),at5=show(s['grid']['5']),at10=show(s['grid']['10'])))
   if k=='A_G3a':
    q=cmp(p,rows);rob[f'x{int(x)}y{int(y)}']=q
    print(x,y,[(fmt(t[0]),fmt(t[1]))for t in q],flush=True)
 save('rounding.csv',out)
 a,b=blocks(data,'A_G3a')[0]
 i=a.row.index(78);j=a.row.index(71);e=F(1,2000)
 def bound(e):
  return (a.low[i]-a.high[j]-2*e-(a.span+2*e)/10)/(b.high[i]-b.low[j]+2*e+(b.span+2*e)/10)
 r=F(99,100)
 assert near(blocks(data,'A_G3a'),F(1,20),r)==bound(Z)
 rob.update(left_original=str(bound(Z)),left_under_rounding=str(bound(e)))
 dump('robust.json',rob)
if __name__=='__main__':main()
