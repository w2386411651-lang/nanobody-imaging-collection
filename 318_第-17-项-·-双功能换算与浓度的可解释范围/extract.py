from pathlib import Path
from html import unescape
import re
s=Path('inputs/us.html').read_text('utf8')
def clear(q):return ' '.join(unescape(re.sub('<[^>]+>',' ',q)).split())
def read(n):
 q=s[s.index('TABLE '+str(n)+'</td>'):]
 body=q[:q.index('</tables>')]
 return [[clear(c)for c in re.findall(r'<td\b[^>]*>(.*?)</td>',r,re.S)]for r in re.findall(r'<tr\b[^>]*>(.*?)</tr>',body,re.S)]

import csv,hashlib
def num(n):
 return [r for r in read(n) if r and r[-1][:1].isdigit()]
def write(path,columns,data):
 with open(path+'.csv','w',newline='',encoding='utf8') as fp:
  w=csv.writer(fp,lineterminator='\n')
  w.writerow(columns.split());w.writerows(data)
def numeric(r):
 return [x for x in r if x]
assert all([numeric(r) for r in num(a)]==[numeric(r) for r in num(b)] for a,b in [(6,55),(23,61),(24,62)])
assert all(r[-3]==s[-3]for r,s in zip(num(2),num(6))) and len(set(r[-3] for r in num(2)))==12
def peaks(n,label):
 a=[r[r.index(label)+1:] for r in read(n) if label in r]
 assert len(a)==10
 return list(zip(*(x+y for x,y in zip(a[:5],a[5:]))))
def timestamp(n,i):
 return next(c for r in read(n) for c in r if c.startswith(str(i)+' w '))
diff=[]
for t in [0,2,3,5,10]:
 a,b=(peaks(n,timestamp(n,t)if t else 'control')for n in (3,54))
 for i,(p,q)in enumerate(zip(a,b),1):
  for j,(u,v)in enumerate(zip(p,q)):
   if u!=v:diff.append((t,i,j,u,v))
assert len(diff)==5 and all(i==3 and not v for t,i,j,u,v in diff)
print('Table 3 vs 54',diff)
x,y=peaks(3,timestamp(3,10)),peaks(54,timestamp(54,10))
w=peaks(3,'10 F/T cycles')
assert all(v[1]=='100'for v in w)
write('dual','id R2 H2 SEC2 R6 H6 pre SEC6 post1 post2 post3 post1_54',
 [[i+1,*r[-2:],w[i][1],*z[-2:],*x[i],y[i][2]]for i,(r,z)in enumerate(zip(num(2),num(6)))])
def decimal(q):
 return re.findall(r'\d+(?:\.\d+)?',q)
m=[]
for n in (42,43,44):
 t=read(n)
 for j in (1,2,3):
  v=[decimal(t[k][j])[-1]for k in range(7,21)]
  v+=decimal(t[21][j])+decimal(t[24][j])
  if j==1 and n>42:
   assert v==m[0][2:];continue
  m.append([f'{n}.{t[3][j]}' if j>1 else '0',t[3][j] if j>1 else '0',*v])
write('content','id month C SEC s1 s2 I i1 P p1 p2 p3 p4 p5 p6 p7 R dR H dH',m)
v=[]
for i,(r,b) in enumerate(zip(num(22),num(24)),1):
 assert r[-4]==b[-2]==str(i)
 a=num(23)[i-1] if i<=5 else None
 if a:assert a[-3]==str(i)
 v.append([i,r[-2],b[-1],*(decimal(a[-2])+decimal(a[-1]) if a else ['']*6)])
write('method','id I22 H24 H23 HL HU R23 RL RU',v)
print('US HTML SHA256',hashlib.sha256(Path('inputs/us.html').read_bytes()).hexdigest())
