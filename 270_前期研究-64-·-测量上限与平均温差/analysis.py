"""Worst-case heat endpoint contrasts from anonymous aggregate totals."""
from public import *
from dual import A,grid,certify,Cmax
def split_totals():
    allrows=[]
    for v in read('source/splits'):
        a,b,c,d,e,g=[F(v[k]) for k in ('n1','mean1','sd1','n2','mean2','sd2')]
        s=a*b+d*e
        q=(a-1)*c*c+a*b*b+(d-1)*g*g+d*e*e
        allrows.append(dict(endpoint=v['endpoint'],row=v['row'],n=int(a+d),sum=s,squares=q,
            squares_if_population=q+c*c+g*g,mean=s/(a+d),sd=sqrt((q-s*s/(a+d))/(a+d-1))))
    for name,n,sl,su,ql,qu in [('m1',175,Sx0,Sx1,Qx0,Qx1),('size',179,Sy0,Sy1,F('1107614.596'),F('1107614.597'))]:
        v=[r for r in allrows if r['endpoint']==name]
        assert len(v)==13 and all(r['n']==n and sl<r['sum']<su and ql<r['squares']<qu for r in v)
        for col in ['sum','squares','squares_if_population']:
            gap=max(r[col]for r in v)-min(r[col]for r in v)
            print(name,col,'range',float(gap))
            assert (gap<F(1,1000000))==(col!='squares_if_population')
    save('totals',allrows)
def contrasts():
    rows=[];keep=[]
    for n in range(173,176):
        for d in range(n-81,99):
            h=n-d
            dp=grid(n,d,X)
            uppery=highysum(d)
            lowerx=certify(dp,n,d)
            full0=(lowysum(d)+95*h-Sx1+sum(xl[:175-n]))/n
            full1=(uppery+95*h-Sx0+sum(xu[n:]))/n
            low1=(uppery-lowerx)/d
            low0=(lowysum(d)-min(Sx1-sum(xl[:175-d]),sum(xu[175-d:])))/d
            assert full0>0>low1>=low0
            # k matched comparisons have a retained top-coded value of 95.
            for k in range(h+1):
                t=d+k
                xhi=min(Sx1-sum(xl[:175-t]),sum(xu[175-t:]))
                xlo=max(Sx0-sum(xu[t:]),lowerx+sum(xl[:k]),sum(xl[:t]))
                lower=(lowysum(d)+95*k-xhi)/t
                upper=(uppery+95*k-xlo)/t
                assert lower<=upper
                keep.append(dict(n=n,d=d,h=h,kept=k,removed=h-k,lower=lower,upper=upper))
            row=dict(n=n,d=d,h=h,lost_low=98-d,lost_top=81-h,lost_x=175-n,
                full_lower=full0,full_upper=full1,uncapped_lower=low0,uncapped_upper=low1,
                max_low_Y=uppery/d,min_low_X=lowerx/d,cost=dp,C_max=int(Cmax(n,h)),
                sufficient_kept=next(i for i,r in enumerate(keep[-h-1:])if r['lower']>0),
                negative_through=max(i for i,r in enumerate(keep[-h-1:])if r['upper']<0))
            rows.append(row)
    save('contrasts',rows)
    save('retained',keep)
    print('cells',len(rows),'retained',len(keep))
    for k in ('full_lower','full_upper','uncapped_lower','uncapped_upper','sufficient_kept','negative_through'):
        print(k,float(min(r[k]for r in rows)),float(max(r[k] for r in rows)))
    for r in rows:
        for t in keep:
            if (t['n'],t['d'])==(r['n'],r['d']):
                if t['kept']>=r['sufficient_kept']:assert t['lower']>0
                if t['kept']<=r['negative_through']:assert t['upper']<0
    # A uniform count bound via nested cuts at a shared bin edge.
    cc=[]
    for a in range(40,91,5):
        ny=sum(v<=a for v in yu);nx=sum(v<a for v in xl)
        cc.append(dict(cut=a,y_below=ny,x_below=nx,guaranteed=max(0,ny-nx-6)))
    save('cutpoints',cc)
    print('max cut',max(v['guaranteed']for v in cc))
if __name__=='__main__':
    split_totals()
    contrasts()
