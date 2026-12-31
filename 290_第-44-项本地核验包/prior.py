from groups import *
def check():
 data=[]
 for name in ['strong3','design4']:
  for j in range(1,1+int(name[-1])):
   x={int(r['row']):int(r['s'+str(j)])for r in read('source/'+name)}
   assert [Counter(x.values())[f]for f in T]==[214,213,213]
   h=Counter((G[i],x[i])for i in U)
   for m in ['base','study']:
    b=bins(m);u={p:len({x[i]for i in v})for p,v in b.items()}
    data.append([name,j,m,len(u),sum(n==1 for n in u.values()),sum((h-Q).values()),'|'.join(sorted(p for p,n in u.items()if n>1))])
 save('prior_check','name column mode sources intact cost divided',data)
 print([v[:6]for v in data])
if __name__=='__main__':check()
