from graph import *
def forced(k,d,h,r,edges,details=False):
 rows={s:list(t) for s,t in bounds(k,d).items()}
 x,l,u,i=rows['2C'][-1];rows['2C'][-1]=(x,u,u,i)
 x,l,u,i=rows['2B'][1];rows['2B'][1]=(x,l,Z,i)
 assert l<=0<=u
 ids,pred=graph(k,r,edges)
 m=len(V)
 labels=[V.index(s)for s,j in ids]
 A=[max(Z,rows[s][j][1])for s,j in ids];B=[rows[s][j][2]for s,j in ids]
 # Each curve is ordered. Retain the strongest implied ratio per pair of curves.
 mat=[[Z]*m for _ in V]
 why={}
 for tag in edges:
  i,j=index(tag)
  mat[i][j]=mat[j][i]=h
 mat[1][4]=1/h
 for i,u in enumerate(pred):
  z=labels[i]
  if B[i]<0:return None
  while u:
   b=u.bit_length()-1;u^=1<<b
   if A[b]<=0:continue
   if B[i]==0:return None
   y=labels[b]
   if A[b]>B[i]*mat[y][z]:
    mat[y][z]=A[b]/B[i]
    if details:why[y,z]=(b,i)
 S=[O]*m
 for count in range(m):
  T=[max([S[j]]+[S[i]*mat[i][j]for i in range(m)if mat[i][j]])for j in range(m)]
  if T==S:break
  S=T
 else:return None
 if not details:return S
 vals={s:[]for s in V}
 for i,(s,j)in enumerate(ids):
  val=max(A[b]*S[labels[b]]for b in range(len(ids))if pred[i]&(1<<b))/S[labels[i]]
  assert A[i]<=val<=B[i]
  vals[s].append(str(val))
 return dict(scales={s:str(v)for s,v in zip(V,S)},ys=vals)
