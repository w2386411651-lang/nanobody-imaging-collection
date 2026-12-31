from moments import *
def scan():
    for g,L,H,a,b in [('S',120,340,440,540),('L',120,780,960,1440)]:
        for mode in ['main','uncorrected','first']+['omit'+str(i+1)for i in range(10)]:
            def norm(t):
                return [float(100*(v/init-1))for j,(v,init)in enumerate(zip(window(g,t,3,mode!='uncorrected'),window(g,0,1 if mode=='first'else 3,mode!='uncorrected')))if mode!='omit'+str(j+1)]
            A=[];B=[]
            def info(t):
                x=norm(t);m=moment(x)
                return [t,abs(sum(x)),sum(map(abs,x)),m[0],m[1]]
            A=[info(t)for t in range(L,H-39,20)]
            B=[info(t)for t in range(a,b-39,20)]
            for (i,r,u,c,d),(j,s,w,e,f)in product(A,B):
                score=100*(1-s/r)
                actual=100*(1-w/u)
                low=100*(1-f/c);hi=100*(1-e/d)
                assert low-1e-7<=actual<=hi+1e-7
                yield [g,mode,i,j,score,actual,low,hi,score-actual,score-hi]
if __name__=='__main__':
    allrows=list(scan())
    stats=[]
    for g,m in sorted(set((r[0],r[1])for r in allrows)):
        z=[r for r in allrows if r[:2]==[g,m]]
        d=[r[-2]for r in z];e=[r[-1]for r in z]
        stats.append([g,m,len(d),*map(lambda t:sum(v>t+1e-8 for v in d),[0,5,10,20]),min(d),median(d),max(d),sum(v>1e-8 for v in e),min(e),max(e)])
    write('window_grid','group mode H_start C_start mean_curve net net_low net_high gap above_upper',[r for r in allrows if r[1]=='main'])
    write('window_summary','group mode count positive gt5 gt10 gt20 gap_min gap_median gap_max outside outside_min outside_max',stats)
    print('Window stress checked',len(allrows))
