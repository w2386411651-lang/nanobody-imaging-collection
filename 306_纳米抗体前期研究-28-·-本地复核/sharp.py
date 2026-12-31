"""Sharp count certificate. Does not use the envelope or threshold grid."""
from cover import *
from itertools import combinations
from collections import Counter
K=['D12','T2a','T27','T4','T8','G3a']
def tags():
 for k in K:
  for s in 'BC':
   for a,b in combinations('123',2):yield k,a+s+':'+b+s
def pinned(k,tag,r,d,h):
 a,b=[nodes(k,t,d,True)for t in tag.split(':')]
 if independent(a)or independent(b):return
 L=h;U=O/h
 for x,l,u,i in a:
  for y,v,w,j in b:
   for m,n,required in ((l,w,x*r<=y),(-u,-v,y<=x*r)):
    if not required:continue
    if n>0:L=max(L,m/n)
    elif n<0:U=min(U,m/n)
    elif m>0:return
 if L>U:return
 beta=(L+U)/2
 assert h<=beta<=O/h and min(a[-1][0],b[-1][0]/r)>=2*max(a[1][0],b[1][0]/r)
 z=sorted(a+[(x/r,l*beta,u*beta,j)for x,l,u,j in b]);ys=[]
 for x,l,u,i in z:
  g=max(v for y,v,_,_ in z if y<=x)
  assert 0<=g<=u and g>=l
  ys.append([str(x),str(g)])
 return {'beta':str(beta),'nodes':ys}
def lower():
 h=F(2,5);d=F(17,100);out={'h':str(h),'d':str(d),'null':{},'comparisons':{},'exclude':{}}
 for k,tag in tags():
  v=pinned(k,tag,O,d,h)
  if v:out['null'][k+'/'+tag]=v
 for k,r in zip(K,[1,1,1,3000,450,7]):
  for j in '123':
   tag=j+'B:'+j+'C'
   v=pinned(k,tag,F(r),d,h);assert v,(k,tag)
   out['comparisons'][k+'/'+tag]={'r':r,**v}
 for k,j,i in [('G3a','1',9),('T4','2',6),('T8','2',9)]:
  a,b=[nodes(k,j+s,d,False)for s in 'BC']
  gap=a[i][1]-a[0][2];height=b[i][2]-b[0][1]
  assert gap>max(h*height,height/h)
  out['exclude'][k]=[j,a[0][-1],a[i][-1],str(gap),str(height)]
 assert len(out['null'])==30
 print('lower',Counter(t.split('/')[0]for t in out['null']))
 print('excluded',[k+'/'+t for k,t in tags()if k+'/'+t not in out['null']])
 return out
def test(l,u,d):
 if d<=0:return
 bad={}
 for k,tag in tags():
  try:reason=contradiction(k,tag,d,l)
  except AssertionError:continue
  bad[k+'/'+tag]=reason
 if len(bad)<6:return
 try:w=[fit('G3a',j,O,d,u)for j in (1,2,3)]
 except AssertionError:return
 return {'lo':str(l),'hi':str(u),'d':str(d),'excluded':bad,'same':w}
# Endpoints in ten-thousandths. Pivots in hundredths of one percentage point.
SLABS=[(3500,1490),(3830,1649),(3835,1651),(3845,1657),(3860,1665),(3890,1681),
       (3960,1715),(4100,1786),(4400,1925),(5000,2200),(7000,2700),(10000,3200)]
def main():
 assert __debug__
 L=Z;rows=[]
 for x,y in SLABS:
  u,d=F(x,10000),F(y,10000);assert L<u
  obj=test(L,u,d);assert obj is not None,(L,u,d)
  print('slab',float(L),float(u),float(d),len(obj['excluded']))
  rows.append(obj);L=u
 assert L==1
 dump('sharp.json',dict(upper=rows,lower=lower()))
if __name__=='__main__':main()
