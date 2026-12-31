from common import *
rows=read('source/geometry')
def iv(r,mode):
 if mode in ['center','cvar']and not r['center']:return None
 lo,hi,margin,cal={'center':('center','center',2,0),'cvar':('cmin','cmax',2,2),'ink':('ink0','ink1',2,0),'ink9':('ink0','ink1',9,0),'wide':('extreme0','extreme1',9,2),'nominal':('ink0','ink1',0,0)}[mode]
 t=D(r['top']);b=D(r['bottom'])
 def axis(y):return D(75)-35*(y-t)/(b-t)
 return axis(D(r[hi])+margin+cal),axis(D(r[lo])-margin-cal)
def dist(a,p):
 return max(0,p[0]-a,a-p[1])
def group(letter):return {int(r['row118']):r for r in rows if r['row118'] and r['panel']in letter}
def compare(keys,g,source,kind,rule):
 labels={j:R[j][source]for j in keys}
 z={j:D(v)for j,v in labels.items()}
 def eps(x):
  return D(5).scaleb(x.as_tuple().exponent-1) if rule=='digit' else D(rule)
 err={i:{j:max(D(0),min(dist(z[i],pt)for pt in g[j])-eps(z[i]))for j in keys}for i in keys}
 e=sorted({q for r in err.values()for q in r.values()}|{D(0)})
 def best(m):return len(matching({i:[j for j in keys if err[i][j]<=m]for i in keys},keys))
 a,b=0,len(e)-1
 while a<b:
  t=(a+b)//2
  if best(e[t])==len(keys):b=t
  else:a=t+1
 return [len(keys),sum(err[j][j]==0 for j in keys),best(0),f(max(err[j][j]for j in keys)),f(e[a])]
def run():
 q=[];todo=[]
 for name in ('B','C','D','BD','CD','BCD'):
  for mode,rule in product(['center','cvar','ink','ink9','wide'],['0','digit','0.25','0.5']):
   g={}
   for row in rows:
    if row['panel']not in name or not row['row118']:continue
    h=iv(row,mode)
    if h:g.setdefault(int(row['row118']),[]).append(h)
   for a in ['other','actual']:
    z=compare(set(g),g,a,mode,rule)
    q.append([name,mode,rule,a,*z])
 for r in rows:
  if not r['row118']:
   for m in ['center','cvar','ink','ink9','wide']:
    todo.append([r['panel'],m,f(dist(D(r['catalog']),iv(r,m)))])
  else:assert D(r['catalog'])==D(R[int(r['row118'])]['other'])
 save('compatible','panels envelope rounding source n fixed unrestricted extra_fixed extra_free',q)
 save('extra','panel envelope distance',todo)
 print(*[z for z in q if z[0]in ('BD','CD','BCD')and (z[2]=='0'or z[2]=='digit'and z[1]=='center')],sep='\n')
 print(todo)
if __name__=='__main__':run()
