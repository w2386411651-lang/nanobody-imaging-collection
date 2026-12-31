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

# Tidy local table of the two strict examples. The displayed signals are
# mathematical witnesses within the stated tolerance, not new observations.
import csv
with Path('two_solutions.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['第六项候选百分数','图示位置秒','标记','活性当量百分数','线带下界RU','线带上界RU',
                '构造信号RU','超出线带像素','相邻斜率RU每百分点','标准覆盖','未处理参考约束'])
    for case in ('14','18.9'):
        for t,r in data['certificates'][case]['extended']['per_time'].items():
            for i,(name,x,a,b,y) in enumerate(zip(r['order'],r['level'],r['low'],r['high'],r['signal'])):
                slope=(y-r['signal'][i-1])/(x-r['level'][i-1]) if i else None
                z=max(0.,a-y,y-b)*abs(data['axes']['B']['y'][1])
                w.writerow([case,t,name,round(x,8),round(a,8),round(b,8),round(y,8),round(z,8),
                            round(slope,8) if i else '', '范围内' if x>=10 else '低端外推',
                            '与未处理参考共用' if name=='B100' else ''])
