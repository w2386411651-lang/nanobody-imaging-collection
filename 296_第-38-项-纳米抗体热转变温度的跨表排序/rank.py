"""Exact two-table rank compatibility, integer hundredths of degrees.
Radius is measured in 1/200 degrees C, allowing half steps."""
from decimal import Decimal as D
from pathlib import Path
import csv,hashlib,json,itertools,statistics as st,random
src=Path('source/other.json')
assert hashlib.sha256(src.read_bytes()).hexdigest()=='2c200cb19303651b7dda75f0632e6ffa1b4d999525f68d70dfe83679a09af948'
def cent(x):
 assert x*100==int(x*100)
 return int(x*100)
v=[(cent(a),cent(b))for i,k,a,b,s in json.loads(src.read_bytes(),parse_float=D)if s=='ok']
def edges(q,t):
 return [[j for j,(x,y)in enumerate(q)if x-a>t and b-y>t]for a,b in q]
def proof(q,t):
 # Minimum chain cover via augmenting paths on two copies of the partial order.
 n=len(q);g=edges(q,t);right={}
 def add(i,seen):
  for j in g[i]:
   if j in seen:continue
   seen.add(j)
   if j not in right or add(right[j],seen):
    right[j]=i;return True
  return False
 for i in range(n):add(i,set())
 left={i:j for j,i in right.items()}
 chains=[]
 for i in range(n):
  if i in right:continue
  a=[i]
  while a[-1]in left:a.append(left[a[-1]])
  chains.append(a)
 X=set(range(n))-set(left);Y=set();todo=list(X)
 while todo:
  i=todo.pop()
  for j in g[i]:
   if j not in Y:
    Y.add(j)
    if j in right and right[j]not in X:X.add(right[j]);todo.append(right[j])
 S=sorted(X-Y,key=lambda i:(sum(q[i]),i))
 vals=[[max(2*q[i][k]-t for i in S[:j+1])for j in range(len(S))]for k in (0,1)]
 return dict(t=t,chains=chains,order=S,vals=vals)
def check(q,p):
 # Check both sides by direct comparison, without using matching or duality code.
 n=len(q);t=p['t'];S=p['order'];C=p['chains']
 assert len(C)==len(S)==len(set(S)) and set(S)<=set(range(n))
 assert sorted(sum(C,[]))==list(range(n))and all(C)
 for seq in C:
  for i,j in itertools.combinations(seq,2):
   assert q[j][0]-q[i][0]>t and q[i][1]-q[j][1]>t
 assert len(p['vals'])==2
 for k,a in enumerate(p['vals']):
  assert len(a)==len(S) and a==sorted(a)
  assert all(abs(s-2*q[i][k])<=t for i,s in zip(S,a))
 return n-len(S)
def test():
 rng=random.Random(947)
 for it in range(400):
  q=[(rng.randrange(10),rng.randrange(10))for _ in range(rng.randint(2,9))]
  t=rng.randrange(6);p=proof(q,t);r=check(q,p)
  # At most 512 subsets, independently check pairwise conditions.
  for seq in itertools.combinations(range(len(q)),len(q)-r+1):
   assert any((q[i][0]-q[j][0])*(q[i][1]-q[j][1])<0 and min(abs(q[i][k]-q[j][k])for k in (0,1))>t for i,j in itertools.combinations(seq,2))
def counts(q):
 dif=[a-b for a,b in q]
 pairs=[(a-x,b-y)for (a,b),(x,y)in itertools.combinations(q,2)]
 inv=[min(abs(a),abs(b))for a,b in pairs if a*b<0]
 tie=sum(a*b==0 for a,b in pairs)
 z=dict(n=len(q),bias=sum(dif)/100/len(q),mae=sum(map(abs,dif))/100/len(q),median=st.median(map(abs,dif))/100,low=min(dif)/100,high=max(dif)/100,pairs=len(pairs),inv=len(inv),ties=tie,inc=len(pairs)-len(inv)-tie,rad=max(inv,default=0)/200)
 for g in [1,2,3]:
  z['diff'+str(g)]=sum(abs(x)>g*100 for x in dif)
  z['flip'+str(g)]=sum(m>=g*100 for m in inv)
  z['eligible'+str(g)]=sum(min(abs(x),abs(y))>=g*100 for x,y in pairs)
 for t in [0,10,20,50,100,200]:
  z['drop'+str(t)]=check(q,proof(q,t))
 return z
def frontier(q):
 return sorted({0,10,20,50,100,200}.union(min(abs(a-x),abs(b-y))for (a,b),(x,y)in itertools.combinations(q,2)if (a-x)*(b-y)<0))
def main():
 assert len(v)==47
 test()
 c=counts(v);loo=[counts(v[:i]+v[i+1:])for i in range(len(v))]
 print(c)
 ext={k:[min(a[k]for a in loo),max(a[k]for a in loo)]for k in c}
 print(ext)
 p=[proof(v,t)for t in frontier(v)]
 Path('rank_proofs.json').write_text(json.dumps(p,separators=(',',':')),encoding='utf8')
 Path('rank_stats.json').write_text(json.dumps(dict(main=c,leave_one=ext),indent=1),encoding='utf8')
 f0=999
 with open('排序界限.csv','w',encoding='utf-8-sig',newline='')as f:
  out=csv.writer(f,lineterminator='\n');out.writerow(['每格允许上下浮动_摄氏度','仍严格冲突的对数','最少需排除的行数','最多可保留的行数','是否改变最少行数'])
  for row in p:
   t=row['t'];n=check(v,row)
   out.writerow([t/200,sum(map(len,edges(v,t))),n,len(v)-n,int(n!=f0)])
   if n!=f0:print(t/200,n,end=' | ')
   f0=n
 print()
 best=sorted(v)
 L=[]
 for i,(a,b)in enumerate(best):L.append(1+max([L[j]for j,(x,y)in enumerate(best[:i])if x<a and y<b],default=0))
 print('Strictly increasing in both (no ties)',max(L))
if __name__=='__main__':main()
