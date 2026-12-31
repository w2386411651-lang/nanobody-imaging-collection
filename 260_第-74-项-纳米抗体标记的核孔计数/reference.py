"""Reference reanalysis, pure Python 3.11+. No network or original images required."""
from pathlib import Path
from statistics import median
from math import comb,fsum
import csv
D=Path(__file__).resolve().parent
def load(file):
    with (D/'source'/(file+'.csv')).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def save(name,head,data):
    with (D/(name+'.csv')).open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        cols=head.split()
        w.writerow(cols)
        for row in data:
            assert len(row)==len(cols)
            w.writerow(format(x,'.12g') if isinstance(x,float)else x for x in row)
def bins(r):return tuple(int(r['k'+str(j)])for j in range(9))
def stats(freq):
    M=sum(freq); assert M>1
    mean=sum(k*f for k,f in enumerate(freq))/M
    q=mean/8
    var=fsum(f*(k-mean)**2 for k,f in enumerate(freq))/(M-1)
    pred=8*q*(1-q)
    expected=[comb(8,k)*q**k*(1-q)**(8-k) for k in range(9)]
    assert abs(fsum(expected)-1)<1e-12 and abs(fsum(k*x for k,x in enumerate(expected))-mean)<1e-12
    tv=fsum(abs(ob/M-ex)for ob,ex in zip(freq,expected))/2
    assert 0<=tv<=1
    return M,mean,q,var,pred,(var/pred if pred else ''),freq[8]/M,expected[8],freq[8]/M-expected[8],tv
def diagnostics(freq):
    # Conditional on total empty sectors, two fixed sectors are jointly dark
    # with probability D(D-1)/[8M(8M-1)] under equal independent occupancy.
    M=sum(freq);D=sum(f*(8-k)for k,f in enumerate(freq))
    pairs=sum(f*comb(8-k,2)for k,f in enumerate(freq))
    expected=28*M*D*(D-1)/(8*M*(8*M-1))
    drops=[]
    for j,f in enumerate(freq):
        if not f:continue
        sub=list(freq);sub[j]-=1
        ratio=stats(sub)[5]
        if ratio!='':drops.append(ratio)
    drops2=[]
    for j,f in enumerate(freq):
        for h in range(j,9):
            if f==0 or freq[h] <= int(j==h):continue
            sub=list(freq);sub[j]-=1;sub[h]-=1
            ratio=stats(sub)[5]
            if ratio!='':drops2.append(ratio)
    # The two-sector diagnostic is an equivalent second-moment summary, not a replication.
    second=sum(k*(k-1)*f for k,f in enumerate(freq))
    assert 2*pairs==56*M-14*(8*M-D)+second
    return D,pairs,expected,min(drops),max(drops),min(drops2),max(drops2)
def main():
    src={r['id']:r for r in load('ref_sources')}
    assert len(src)==28 and all(s['status']=='ok' for s in src.values())
    lines=[];split=[];groups={};full={}
    for r in load('ref_hist'):
        i=r['id'];s=src[i];freq=bins(r)
        assert s['status']=='ok'
        assert sum(freq)==int(s['sites'] if r['select']=='all' else s['restricted'])
        key=(r['radius'],r['rotation'],r['select'])
        if key==('53.7','0','all'):full[i]=freq
        v=stats(freq)
        lines.append((i,s['group'],*key,*v))
        groups.setdefault(key,[]).append((i,v))
    assert len(groups)==6 and set(full)=={i for i,s in src.items()if s['status']=='ok'}
    partition={}
    for r in load('ref_within'):
        i=r['id'];freq=bins(r)
        split.append((i,src[i]['group'],r['filenumber'],*stats(freq)))
        partition.setdefault(i,[]).append(freq)
    for i,rows in partition.items():assert tuple(map(sum,zip(*rows)))==full[i]
    save('reference_dark','id group empty_sectors pairs_in_same_ID conditional_expected_pairs leave_one_ratio_min leave_one_ratio_max leave_two_ratio_min leave_two_ratio_max',[(i,src[i]['group'],*diagnostics(f))for i,f in full.items()])
    header='sites mean_K q sample_variance binomial_variance variance_ratio full_fraction predicted_full full_difference total_variation'
    save('reference','id group radius rotation select '+header,lines)
    save('reference_within','id group filenumber '+header,split)
    summary=[]
    for key,rows in groups.items():
        assert len(rows)==len(full)==len(set(i for i,v in rows))
        for cat in ['all']+sorted({src[i]['group']for i in full}):
            chosen=[v for i,v in rows if cat=='all'or src[i]['group']==cat]
            ratios=[v[5]for v in chosen if v[5]!='']
            assert ratios
            summary.append((*key,cat,len(chosen),sum(v[0]for v in chosen),len(ratios),sum(d>1 for d in ratios),min(ratios),median(ratios),max(ratios),sum(v[8]>0 for v in chosen),median(v[8]for v in chosen),median(v[9]for v in chosen)))
    save('reference_summary','radius rotation select group files sites finite_ratios above_one min_ratio median_ratio max_ratio full_above_expected median_full_difference median_total_variation',summary)
    print('2019 occupancy',len(full),'files,',sum(sum(fr)for fr in full.values()),'positive IDs,',len(lines),'analyses')
if __name__=='__main__':main()
