import json
from pathlib import Path
from five_exact import X,Y,PAR,HEIGHT,prove
def read(n):return json.loads(Path(n+'.json').read_bytes())
g=read('coordinates');r=read('results')
i=[0,128,204,268,310]
assert [g['ben_C']['x'][j]for j in i]==list(map(float,X))
assert [g['ben_C']['y'][j]for j in i]==list(map(float,Y))
names=['FcRn_A','FcRn_B','c1r_A','c1r_B','S10_B_Tb','S10_B_d2','S10_C_Tb','S10_C_d2','ben_A','ben_B','ben_C']
rows=[]
for n in names:
 name=n.replace('c1r','C1r').replace('ben','流式').replace('_',' ')
 rows.append([name,str(r[n]['e'])+(' 点'if n.startswith('S10')else' 像素'),r[n]['zero_one']is not None,r[n]['free_one']is not None,r[n]['h']['status']=='fit'])
assert sum(len(g[n]['x'])for n in names)==5016
assert [sum(t[j]for t in rows)for j in range(2,5)]==[6,8,9]
d=dict(x=list(map(float,X)),y=list(map(float,Y)),height=float(HEIGHT),par=[list(map(float,row.split()))for row in PAR],gaps=prove(),rows=rows)
Path('index.html').write_text(Path('layout.html').read_text(encoding='utf8').replace('__DATA__',json.dumps(d,ensure_ascii=False)),encoding='utf8')
