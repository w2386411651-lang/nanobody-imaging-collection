from search import *
def run_extra():
 out=[]
 for row in inp('source/external'):
    i=int(row['row'])
    for n,sd in [(3,1),(2,1),(3,0)]:
        row['n']=n
        if realtest(box(row,F(1)),n,sd)!='open':continue
        v,x=sample(row,sd,5182+100*sd+i,10 if n>2 else 2)
        print(i,n,sd,round(float(v),6),flush=True)
        if v<1:out.append([i,n,sd,' '.join(format(q,'.14g')for q in x)])
 put('external_witness','row n sd normalized',out)
if __name__=='__main__':run_extra()
