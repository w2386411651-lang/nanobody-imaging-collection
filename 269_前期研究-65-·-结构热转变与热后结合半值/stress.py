from public import *
def settings():
    for name,ids in [('base','JCH'),('addY','JCHY'),('five','JCHYT'),('fusion','JCHYTF'),('JCY','JCY'),('JY','JY')]:
        for k,kw in [('standard',{}),('first',dict(first=True)),('last',dict(last=True)),('wide',dict(wide=True)),('wide_first',dict(wide=True,first=True)),('omit_95J',dict(trim=95)),('omit_90J',dict(trim=90))]:
            yield name,k,ids,kw
        for d in [0.5,1,2,3,4,5,6,7,8,10]:
            for x in [0,.75,2.2]:
                yield name,'pp'+fmt(d)+'_tm'+fmt(x),ids,dict(delta=d,extra=x)
        for x in [0.5,.725,.726,1,2,2.1175,2.118,2.5,3,5]:
            yield name,'tm'+fmt(x),ids,dict(extra=x)
        for t in range(30,91):
            yield name,'q'+str(t),ids,dict(p=t)
def margins():
    for name,ids in [('base','JCH'),('addY','JCHY'),('JY','JY')]:
        for x in [0,.725,.726,2.118]:
            for e in [0,2.5,5,7.5,10,15,20]:
                def val(k):
                    return stats(dataset(ids,delta=k/10000,extra=x))[5]
                lo,hi=-1,300001
                while hi-lo>1:
                    m=(lo+hi)//2
                    if val(m)<=e:hi=m
                    else:lo=m
                yield [name,x,e,lo/10000 if lo>=0 else '',hi/10000 if hi<=300000 else '',val(lo) if lo>=0 else '',val(hi) if hi<=300000 else '']
if __name__=='__main__':
    scenarios=[];allrows=[]
    for name,k,ids,kw in settings():
        r=dataset(ids,**kw)
        q=paths(r)
        scenarios.append([name,k,*stats(r),bound(q,inf),spread(q,2.5),spread(q,5),sum(i.gaps>0 for i in r)])
        if name in ['base','addY','fusion']:
            for i in r:allrows.append([name,k,*i])
    save('stress','sample variant '+cols+' free_offset D_at_2_5 D_at_5 gaps',scenarios)
    save('ranges','sample variant id paper tm_lo tm_hi lo hi choices can_recover patterns gaps',allrows)
    save('breaks','sample extra_tm tolerance last_fail first_pass err_fail err_pass',margins())
    print('Sensitivity scenarios:',len(scenarios))
