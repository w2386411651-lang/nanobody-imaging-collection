from robust import *
def convolve(a,b):
 out={}
 for i,(p,w)in a.items():
  for j,(q,u)in b.items():
   if i+j not in out or out[i+j][0]>p+q:out[i+j]=(p+q,w|u)
 return out
def budget(c,plan,sg):
 q={k:[{0:(0,0)}]*((1<<len(k))-1)+[{0:(sg*v,0)}]for k,v in c.items()if k}
 for step,(i,rest,ops) in enumerate(plan[0]):
  v=[]
  for a,terms in enumerate(ops):
   x={a&1:(0,(a&1)<<i)}
   for k,b in terms:x=convolve(x,q[k][b])
   if a&1:
    for j,t in x.items():
     if j not in v[-1]or v[-1][j]>t:v[-1][j]=t
   else:v.append(x)
  q[step]=v
 x={0:(sg*c[()],0)}
 for k in plan[1]:x=convolve(x,q[k][0])
 assert set(x)==set(range(len(plan[0])+1))
 return x
def run_budget(K):
 score,E,mae,U,diag=make(K);plan=tables(score[0],K);out=[]
 for r in csv.DictReader(open('limits%d.csv'%K,encoding='utf-8-sig')):
  if r['status']!='both':continue
  i,j=int(r['i']),int(r['j']);s=sgn(int(r['start']));q=int(r['error'])
  if r['metric']=='rho':
   c=diff(score[i],score[j]);x=budget(c,plan,s)
  else:
   c=diff(mae[i],mae[j]);x={0:(s*c[()],0)}
   for a,k in enumerate(sorted(range(K),key=lambda i:s*c[i,]),1):
    v,w=x[a-1];x[a]=(v+s*c[k,],w|(1<<k))
  assert min(v for v,w in x.values())==(int(r['approx_min'])if s>0 else -int(r['approx_max']))
  assert x[K][0]==s*int(r['end'])and x[0][0]>q
  a=min(n for n,(v,w)in x.items()if v<q)
  b=min(n for n,(v,w)in x.items()if v< -q)
  prior=min(x[n][0]for n in range(a));v,w=x[b]
  assert prior>=q and w.bit_count()==b and s*value(c,w)==v
  out.append([r['metric'],r['A'],r['B'],int(x[K][0]<-q),a,b,prior-q,-v-q,r['scale'],w])
 with open('cost%d.csv'%K,'w',encoding='utf-8-sig',newline='')as f:
  o=csv.writer(f,lineterminator='\n');o.writerow('metric A B endpoints lower upper clearance_before clearance_after scale example'.split());o.writerows(out)
 for t in ['rho','mae']:
  print(K,t,Counter(r[5]for r in out if r[0]==t),'unclear',sum(a[4]!=a[5]for a in out if a[0]==t))
  print('first pair',[(a[1:6])for a in out if a[0]==t and 'SVR/esm1b'in a[1:3]])
if __name__=='__main__':
 for k in [47,53]:run_budget(k)
