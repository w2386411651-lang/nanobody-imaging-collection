from exact import *
from extract import dump,Path,csv,json
from collections import Counter,defaultdict
PRIMARY=['target','background','vector','blank']
def main():
 assert __debug__
 s=json.loads(Path('panels.json').read_bytes())
 results={};stats=defaultdict(Counter)
 for i,j in enumerate(s['jobs']):
  k,g=j['id'],j['group']
  if not i%20:print(i,k,flush=True)
  y=trial(inputs(s['series'],j),g in PRIMARY)
  results[k]=dict(**j,**y)
  for h,e in enumerate(y['settings']):
   z=stats[(g,h)]
   z['n']+=1;z[e['free']]+=1;z['valid']+=e['fit']!='none';z['flat']+=e['plateau']!='none'
   z['hit']+=e['hit']
   z['forced']+=e['free']in ('left','right')and e['fit']!='none'
 dump('results.json',results)
 with open('ranges.csv','w',encoding='utf-8-sig',newline='')as f,open('boundary.csv','w',encoding='utf-8-sig',newline='')as h:
  a=csv.writer(f);b=csv.writer(h)
  a.writerow('id group H d baseline free_category fit_category flat_category hit min_W_pct max_W_pct fold_at_min fold_at_max'.split())
  b.writerow('id H free_any pin_any free_same pin_same flat_left flat_right free_not_right free_not_left'.split())
  for k,y in results.items():
   for e in y['settings']:
    a.writerow([k,y['group'],float(F(e['H'])),float(F(e['d'])),'pinned'if y['pin']else 'free',e['free'],e['fit'],e['plateau'],int(e['hit']),*[float(F(e[v][u]))*m if v in e else '' for u,m in [('W',100),('fold',1)]for v in ['min','max']]])
    if 'threshold'in e:b.writerow([k,float(F(e['H'])),*map(lambda x:float(F(x)),e['threshold'].values())])
 with open('counts.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.writer(f)
  head='n none same both left right valid flat forced hit'.split()
  w.writerow(['group','H','d',*head])
  for (g,h),z in stats.items():w.writerow([g,*map(float,SET[h]),*[z[v]for v in head]])
 print('done',len(results))
if __name__=='__main__':main()
