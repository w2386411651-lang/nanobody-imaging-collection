from membership import *
Path('tmp').mkdir(exist_ok=True)
for key,name in [('design3','op3'),('strong3','strong3'),('four_plan','share4')]:
 w={int(v['row']):tuple(list(v.values())[1:])for v in read(key)}
 Path('tmp/'+name+'.txt').write_text(''.join(str(g)+' '+' '.join(w[g])+'\n'for g in sorted(set(src.values()))),encoding='ascii')
