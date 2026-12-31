"""Two first-pass optimistic masks from the 47-row gap search, then final choices."""
from check_witness import scorer,csv
def main():
 f=scorer()
 rows=list(csv.DictReader(open('frontier.csv',encoding='utf-8-sig')))
 for b,mask,n,i,j in [(11,310590308698,6,22,48),(22,110839495000179,9,22,54)]:
  row=next(r for r in rows if r['budget']==str(b) and r['mode']=='gap'and r['K']=='47')
  for choice,w,expect in [('first',mask,n),('final',int(row['mask']),int(row['maximum']))]:
   assert w.bit_count()<=b and len(f(w,'gap'))==expect
   print(b,choice,w,expect,next((v[2:] for v in f(w,'rho')if v[:2]==(i,j)),None))
if __name__=='__main__':main()
