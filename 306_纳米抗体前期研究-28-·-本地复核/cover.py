"""Check a finite cover of all positive gain caps H>=1, without optimization.
Only data extraction is shared with the analysis. The proof uses raw intervals.
"""
from read_cftr import F,load,dump
D=load()[0];Z=F(0);O=F(1)
# h_min%, h_max%, d%, non-right ratio%, same-condition control
CASES={'T4':[(0,5,12,40,'1B:2B'),(5,10,15,75,'1C:2C'),(10,20,23,100,'1C:2C'),(20,100,36,100,'1C:2C')],
 'G3a':[(0,10,5,75,'1B:3B'),(10,20,10,100,'1C:3C'),(20,50,25,100,'1C:3C'),(50,100,35,100,'1C:3C')],
 'T8':[(0,20,15,100,'2C:3C'),(20,30,16,75,'2C:3C'),(30,50,22,100,'2C:3C'),(50,70,27,100,'2C:3C'),(70,100,30,100,'2C:3C')]}
def nodes(k,tag,d,pinned):
 t=D['A_'+k+'_'+tag[0]+'_'+tag[1]]
 vals=[F(c)for _,_,y in t for c in y]
 w=d*(max(vals)-min(vals))
 z=sum(map(F,t[0][2]))/2
 out=[]
 for x,i,y in t:
  l,u=sorted(map(F,y))
  if pinned and F(x)==0:l=u=Z
  elif pinned:l-=z+w;u+=w-z
  else:l-=w;u+=w
  out.append((F(x),l,u,i))
 return out
def independent(rows):
 return next(((i,j)for x,l,_,i in rows for y,_,u,j in rows if x<=y and l>u),None)
def constraint(lo,hi,a,b,reason):
 # a <= b*beta
 if b>0 and a/b>lo[0]:lo=(a/b,reason)
 if b<0 and (hi[0]is None or a/b<hi[0]):hi=(a/b,reason)
 if not b and a>0:lo=(O,reason);hi=(Z,reason)
 return lo,hi
def contradiction(k,tag,d,h):
 a,b=[nodes(k,s,d,True)for s in tag.split(':')]
 for name,data in zip(tag.split(':'),(a,b)):
  bad=independent(data)
  if bad:return ['order',name,*bad]
 lo=(h,'h');hi=(O/h if h else None,'1/h')
 for x,l,u,i in a:
  for y,v,w,j in b:
   if x<=y:lo,hi=constraint(lo,hi,l,w,[i,j,'B<=C'])
   if y<=x:lo,hi=constraint(lo,hi,-u,-v,[i,j,'C<=B'])
 assert hi[0]is not None and lo[0]>hi[0],(k,tag,d,h,lo,hi)
 return ['gain',str(lo[0]),lo[1],str(hi[0]),hi[1]]
def fit(k,j,r,d,h,pin=False):
 a,b=[nodes(k,str(j)+s,d,pin)for s in 'BC']
 assert independent(a)==independent(b)==None
 assert min(a[-1][0],b[-1][0]/r)>=2*max(a[1][0],b[1][0]/r)
 lower=[(l,w)for x,l,u,i in a for y,v,w,t in b if x*r<=y]
 upper=[(u,v)for x,l,u,i in a for y,v,w,t in b if y<=x*r]
 lo=(h,None);hi=(O/h,None)
 for l,w in lower:
  for u,v in upper:lo,hi=constraint(lo,hi,l-u,w-v,None)
 beta=(lo[0]+hi[0])/2
 alpha=(max(l-w*beta for l,w in lower)+min(u-v*beta for u,v in upper))/2
 if pin:assert alpha==0
 assert h<=beta<=1/h
 pts=a+[(x/r,alpha+l*beta,alpha+u*beta,i)for x,l,u,i in b]
 ys=[]
 for x,l,u,i in sorted(pts):
  v=max(y for q,y,_,_ in pts if q<=x)
  assert l<=v<=u
  ys.append([str(x),str(v)])
 return dict(block=j,beta=str(beta),alpha=str(alpha),nodes=ys)
def main():
 assert __debug__
 out={}
 for k,cases in CASES.items():
  out[k]=[];last=Z
  for s,t,p,q,tag in cases:
   l,u,d,r=[F(v,100)for v in (s,t,p,q)]
   assert l==last and l<u and 0<r<=1
   last=u
   block=contradiction(k,tag,d,l)
   nodes=[fit(k,j,r,d,u)for j in ([1] if k=='T8'else [1,2,3])]
   out[k].append(dict(lo=str(l),hi=str(u),d=str(d),r=str(r),control=tag,impossible=block,witness=nodes))
   print(k,s,t,p,q,tag,block[0])
  assert last==1
 dump('cover.json',out)
if __name__=='__main__':main()
