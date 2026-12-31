"""Restore numeric records from six hash-pinned HDF5 arrays only."""
from analysis import *
from struct import Struct
def main(folder):
    desc=read('source/members');R={};T=[]
    st=Struct('<I10fII')
    for row in sorted(desc,key=lambda x:int(x['member'])):
        k=int(row['member']);p=folder/(str(k)+'.hdf5')
        buf=p.read_bytes();assert sha256(buf).hexdigest()==row['sha256']
        n=int(row['n_rows'])
        for i in range(n):
            rec=buf[4096+i*st.size:4096+(i+1)*st.size]
            arr=st.unpack(rec)
            if k<87:
                assert rec not in R
                R[rec]=({84:1,83:2,85:3,86:4}[k],i)
            else:
                ring,j=R.pop(rec) if k==87 else ('','')
                T.append((k,i,arr[-2],*[repr(v)for v in arr[1:4]],ring,j))
    assert not R and len(T)==24681
    write('source/coordinates','member row0 group_input x_px y_px z_nm round round_row0',T)
if __name__=='__main__':
    import sys
    main(Path(sys.argv[1]))
