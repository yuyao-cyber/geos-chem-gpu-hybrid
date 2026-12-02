import sys, numpy as np, netCDF4 as nc
B="/shared/bench/gchp/"; F="/Restarts/gcchem_internal_checkpoint"
ds={k:nc.Dataset(B+k+F) for k in ["gt_unset","gt_fma","gt_hyb","writetest_hybrid"]}
for v in ["SPC_IHOO1","SPC_IHOO4","SPC_ISOP"]:
    s=ds["gt_unset"][v][:].astype("f8").squeeze()
    print("==",v,"shape",s.shape)
    for k in ["gt_fma","gt_hyb","writetest_hybrid"]:
        d=np.abs(ds[k][v][:].astype("f8").squeeze()-s); tot=d.sum()
        i=np.unravel_index(np.argmax(d),d.shape)
        top=np.sort(d.ravel())[::-1]
        print(f"  {k:17s} sum|d|/sum|s|={tot/np.abs(s).sum():.2e}  max cell {i} rel={d[i]/max(abs(s[i]),1e-30):.2e}  top1 share={top[0]/tot:.2f} top10 share={top[:10].sum()/tot:.2f}  ncells>1%={(d>0.01*np.abs(s)+1e-30).sum()}")
a=ds["gt_hyb"]; b=ds["writetest_hybrid"]
n=sum(1 for v in a.variables if a[v].ndim>=3 and not np.array_equal(a[v][:],b[v][:]))
print("gt_hyb vs writetest_hybrid (Nov 17, pre-fix exe/lib): differing vars =",n)
