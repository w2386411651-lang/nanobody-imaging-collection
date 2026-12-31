"""Post-hoc sensitivity to the baseline. Eliminate s exactly for an interval in b."""
from count import *
from reader import mean,var
def project(lines):
 low=[];hi=[];none=[]
 for a,b,c,o in lines+ [(-1,0,0,True)]:
  if a==0:none.append((b,c,o))
  elif a<0:low.append((a,b,c,o))
  else:hi.append((a,b,c,o))
 for a,b,c,o in low:
  for t,u,v,p in hi:
   none.append((t*b-u*a,t*c-v*a,p or o))
 L=U=None;P=Q=False
 for b,c,o in none:
  if b==0:
   if c>0 or c==0 and o:return None
   continue
  x=F(-c,b)
  if b>0:
   if U is None or x<U:U=x;Q=o
   elif x==U:Q=Q or o
  else:
   if L is None or x>L:L=x;P=o
   elif L==x:P=P or o
 if L is not None and U is not None and (L>U or L==U and (P or Q)):return None
 return [L,U,P,Q]
def sets(key,Q,h):
 X,rank,W,pair,ed,R=instance(Q,h,F('.17'),None)
 I=range(3)
 base=rank[:1];actual=base+[u for i,j in combinations(range(len(X)),2)for u in pair(i,j,I,I)]
 allc=base+W
 if key=='T32':
  e=expand(Q)[0]*F('.17')
  H=F('2.5')
  caps=[line(0,H-1,max(y)-e-H*(min(y)+e))for z,j,y in X]
  allc+=caps
 result={name:project(u)for name,u in [('rank_no_cap',rank),('file_no_cap',actual),('universal',allc)]}
 for name,v in result.items():
  print(key,name, [float(x) if x is not None else None for x in v]if v else None)
 return result
def main():
 p=get('panels');res={}
 for k,h in [('T32',1),('P3_9',2)]:
  Q=rows(p[k])
  result=sets(k,Q,h)
  if k=='T32':
   z=Q[0][-1];D=expand(Q)[0]
   result['zero_values']=z
   assert result['file_no_cap'][0]>max(z)
   # finite H for the full baseline window, check ranks/file at a fixed zero
   for v in [*z,mean(z)]:
    from solve import pin
    target=[(F(0),31,[v]*3),*Q[1:]]
    assert expand(target)[0]==D
    result['fixed_'+str(v)]=[bool(pin(target,h,m,F('2.5'))(F('.17')))for m in ('rank','file','all')]
    print(float(v),result['fixed_'+str(v)])
  else:
   t=[q for x,j,y in Q for q in y];BSA=max(u for x,j,y in rows(p['P3_11'])for u in y)
   print('BSA',float(BSA),'lower observed',float(min(t)))
   result.update(low=min(t),control_max=BSA)
  res[k]=result
 dump('baseline',res)
if __name__=='__main__':main()
