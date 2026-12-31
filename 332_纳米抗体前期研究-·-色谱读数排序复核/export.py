"""Portable evidence table. Centers of boxes are not observations. The paths are constructed counterexamples."""
import csv,io
from check import w,q,study,rect
from pathlib import Path

if not __debug__:raise SystemExit('Assertions required')
paths=study()
def emit(name,rows):
    f=io.StringIO(newline='')
    csv.writer(f,lineterminator='\n').writerows(rows)
    Path(name).write_bytes(f.getvalue().encode('utf8'))
rows=[['panel','case','index_0','pixel_x','pixel_y_panel','y_offset','RGB_decimal','x_lo_pct','x_hi_pct','y_lo_pct','y_hi_pct','chain_0','pair_0','direction']]
for k,u in w.items():
    for name,(m,p,e) in q['cases'].items():
        z=q['panels'][k][name]
        cid={j:i for i,ids in enumerate(z['chains']) for j in ids}
        pid={j:i for i,ids in enumerate(z['sign_pairs']) for j in ids}
        for i,a in enumerate(u['witnesses'][m]):
            rows.append(['upper' if k=='0' else 'lower',name,i,*a[:2],k,a[2],
                         *[f'{float(r):.9f}' for r in rect(a,p,e)],cid.get(i,''),pid.get(i,''),
                         'share up area down' if i in z['up_down'] else 'share down area up' if i in z['down_up'] else ''])
emit('intervals.csv',rows)
ex=[['panel','case','index_0','example_x_pct_exact','example_y_pct_exact','x_pct','y_pct']]
for k in w:
    for i,x,y in paths[k,'base']:
        ex.append(['upper' if k=='0' else 'lower','base',i,str(x),str(y),f'{float(x):.12f}',f'{float(y):.12f}'])
emit('constructed.csv',ex)
print(len(rows)-1,'interval records,',len(ex)-1,'example positions')
