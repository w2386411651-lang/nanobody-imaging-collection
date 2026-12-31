from series import *
def threshold(td,mode,p,qv=None):
    def test_step(x):
        if qv is None:q=qdict()
        else:q=qv
        m,_=graph(win(F(x,100000)),q,p,mode,td=td)
        return solve(m,td)[0]=='fits'
    a=-1;b=800000
    assert test_step(b)
    while b-a>1:
        k=(a+b)//2
        if test_step(k):b=k
        else:a=k
    return [max(0,a)/100000,b/100000]
def settest():
    rows=[];masks=[];obs=[]
    for mode,p in product(['core','more'],[None,1]):
        for td in TD:rows.append([mode,style(p),'central',name(td),*threshold(td,mode,p)])
    for td in [[0,3],days]:
        rows.append(['core','limited','lower',name(td),*threshold(td,'core',1,qdict(ab=[-1]*4))])
    for e,mode,p in [(1,'more',None),(4,'core',None),(4,'core',1)]:
        # Offsets shared. Highest level may be the next-to-top at follow-up.
        ZZ=win(e);qv=qdict()
        labels=[tags(k,t)for t in [3,7]for k in keys]
        for mask in range(256):
            miss=[x for i,x in enumerate(labels) if (1<<i)&mask]
            mat,w=graph(ZZ,qv,p,mode,miss)
            masks.append([e,mode,style(p),mask,'+'.join(miss) or 'none',*test(mat,days)])
        for miss in [[x]for x in labels]+[labels,labels[:4],labels[4:],['B7a','B7b']]:
            mat,w=graph(ZZ,qv,p,mode,miss,'skip')
            obs.append([e,mode,style(p),'+'.join(miss),*test(mat,days)])
    write('threshold','anchors shape input dates low high',rows)
    write('rank','padding anchors shape mask half_labels status direction limit',masks)
    write('removed','padding anchors shape discarded status direction limit',obs)
if __name__=='__main__':settest()
