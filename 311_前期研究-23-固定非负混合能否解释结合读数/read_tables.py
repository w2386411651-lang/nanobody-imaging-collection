from tables import *
import json
def locate(part,h,*folders):
 for root in ('source',*('../'+x+'/source'for x in folders)):
  for path in Path(root).glob('*'+part+'*.xlsx'):
   if hashlib.sha256(path.read_bytes()).hexdigest()==h:return path
 raise FileNotFoundError(part)
a=locate('45419','6ad937c5debf5e12d439eb4d563fe9b7a07ef708a6f3447cf7a4c7c808edb818','20_shapecheck','nanobody_shapecheck_20261228')
b=locate('9166','e8679e5d308d90dc4cf7b0b879d2de06f8bcb79fd1a7117668a7f8b65484436b','21_transfer','nanobody_transfer_20261228')
c=locate('9265','00508f871fc80600a623a70b02316138809997a9d3ac09869920f6f875286baf')
def mean(v):
 w=[t for t in v if t!=None]
 return sum(w)/len(w) if w else None
data={};raw={}
def emit(k,rows,avg=False):
 d=dict(x=[],l=[],u=[],rows=[])
 for x,r,y in sorted(rows):
  v=[t for t in y if t!=None]
  if avg:v=[mean(v)]
  d['x'].append(str(x));d['l'].append(str(min(v)));d['u'].append(str(max(v)));d['rows'].append(r)
 assert k not in data and len(rows)>2 and len(set(d['x']))==len(rows)
 data[k]=d
def series(k,rows):
 rows=sorted(rows)
 raw[k]=[[str(x),r,[str(q)if q!=None else None for q in y]]for x,r,y in rows]
 emit(k,rows);emit(k+'__means',rows,True)
 for i,(_,r,_) in enumerate(rows):emit(k+'__omit_'+str(r),rows[:i]+rows[i+1:])
def block(d,start,first,last,width):
 j=next(j for j in range(200)if col(j)==start)
 return [(d[i][start],i,[d[i].get(col(j+h+1))for h in range(width)])for i in range(first,last+1)]
spr=dict(sheet(a,'Fig 2',13))
for name,xcol,end in [('1','EQ',12),('5','EV',10),('6','FA',11),('7','FF',12),('13','FK',10)]:
 k='SPR_'+name
 rows=block(spr,xcol,4,end,3)
 assert all(x>0 for x,r,y in rows)
 series(k,rows)
 if xcol in spr.get(end+1,{}):
  assert spr[end+1][xcol]==0
  emit(k+'__zero',block(spr,xcol,4,end+1,3))
 for row,t in {'1':[(9,'0.4096'),(9,'0.4')],'6':[(11,'0.016')]}.get(name,[]):
  emit(k+'__label_'+t,[(F(t)if r==row else x,r,y)for x,r,y in rows])
bli=dict(sheet(a,'Supp Fig 3',10))
for name,xcol in [('1','BB'),('6','BH'),('7','BK'),('13','BN')]:
 series('BLI_'+name,block(bli,xcol,4,10,1))
tr=dict(sheet(b,'Figure S10',120))
for tag,first,last,start,n,w in [('B_d2',89,95,1,5,3),('B_Tb',100,106,1,3,3),('C_Tb',113,120,1,3,1),('C_d2',113,120,4,3,1)]:
 k='S10_'+tag
 def norm(i):
  return [mean([tr[i].get(col(start+w*j+h))for h in range(w)])for j in range(n)]
 def normalized(end,reference):
  anchor=norm(reference)
  assert all(z>0 for z in anchor)
  return [(tr[i]['A'],i,[100*z/v if z is not None else None for z,v in zip(norm(i),anchor)])for i in range(first,end+1)]
 rows=normalized(last,last)
 series(k,rows)
 emit(k+'__complete',[row for row in rows if None not in row[2]])
 if k=='S10_B_Tb':
  emit(k+'__extra',normalized(107,107))
  emit(k+'__extra_same_scale',normalized(107,106))
mg=dict(sheet(c,'Figure 1c',21))
for k,start,first in [('G1',5,2),('G2',14,5)]:
 rows=[(mg[i]['B'],i,[mg[i][col(j)]for j in range(first,first+3)])for i in range(start,start+8)]
 series(k,rows)
def dump(name,o):Path(name).write_bytes((json.dumps(o,indent=1)+'\n').encode())
dump('raw.json',raw);dump('data.json',data)
print('series',len(raw),'cases',len(data))
for k in raw:print(k,len(data[k]['x']),data[k]['rows'],sum(v!=None for x,r,vals in raw[k]for v in vals))
