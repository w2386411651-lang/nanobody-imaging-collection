from geometry import *
def main():
 rows=[];result={}
 for n,v in json.loads(Path('coordinates.json').read_bytes()).items():
  e=v['e']
  z=minbox(v,False);o=minbox(v,True)
  q=hb(v)
  result[n]=dict(e=e,zero=z,free=o,h=q,zero_one=solve(v,e,1,False),free_one=solve(v,e),double=solve(v,2*e),half=solve(v,e/2))
  l,u=[b[0]for b in q['bounds']]if q['status']=='fit'else ('','')
  r=dict(panel=n,count=len(v['x']),e=e,fixed_zero=z[-1],free_zero=o[-1],one_possible=result[n]['free_one']is not None,twice=result[n]['double']is not None,h_status=q['status'],lower_inside=l,upper_inside=u)
  print(n,round(z[-1],4),round(o[-1],4),q['status'],l,u,flush=True)
  rows.append(r)
  Path('results.json').write_text(json.dumps(result,indent=1))
 with open('panels.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
