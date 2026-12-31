"""Fill the local chart from verified aggregates. No network."""
from pathlib import Path
import json,re
p=Path('index.html')
s=p.read_text(encoding='utf-8')
data=json.loads(Path('results.json').read_text(encoding='utf-8'))
body=json.dumps(data,separators=(',',':'))
assert '<' not in body
html,n=re.subn('(<script id="local" type="application/json">).*?(</script>)',lambda m:m[1]+body+m[2],s,flags=re.S)
assert n==1
p.write_bytes(html.encode('utf-8'))
import csv
with Path('pairs.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['图示位置_秒','序号','A同行_RU','B_RU','B比A同行','A下一条_RU','B减A下一条_RU'])
    for t,z in data['slices'].items():
        a,b=[v['center'] for v in z['values']]
        for i,x in enumerate(b):
            w.writerow([int(t),i+1,*[round(y,7) for y in (a[i],x,z['direct'][i],a[i+1],z['neighbor'][i])]])
with Path('trace.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['A横坐标_像素','B横坐标_像素','触及读图下边界','序号','同行差_像素','邻行差_像素','错两行差_像素','邻行线带分离'])
    for z in data['trace']['140']['rows']:
        for i in range(7):
            w.writerow([z['x'],z['x']+652,int(z['clipped']),i+1,z['same'][i],z['neighbor'][i],
                        z['other'][i] if i<6 else '',int(z['gap'][i]>0)])

