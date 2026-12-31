from refine import *
def extra():
 for i,k in [(33,'full'),(33,'sel'),(47,'full'),(93,'sel'),(22,'nine')]:
  f=Path('final')/(k+str(i)+'.json')
  c=Case(i);v=json.loads(f.read_text());pair=v['sides']
  pool=mix(c,[a['inner']for a in pair])if k=='full'else set(getattr(c,k).tolist())
  for j,(a,s)in enumerate(zip(pair,(-1,1))):
   if abs(a['inner']['m']-a['outer'])<.0004:continue
   new=testside(c,k,a['inner'],s,pool,.0004,300)
   if not new['fail']:pair[j]=new
   print(i,k,j,len(new['fail']),new['nodes'],new['inner']['m'],new['outer'],flush=True)
  f.write_text(json.dumps(v,separators=(',',':'),allow_nan=False),encoding='utf8')
if __name__=='__main__':extra()
