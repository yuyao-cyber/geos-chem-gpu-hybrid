#!/bin/bash
#SBATCH -J fixbuild -N 1 --exclusive -o /shared/logs/gchp_fix_build.%j.log
# Rebuild after the auto-reduce fix + verbose-gated prints: Classic (fixed build dir) and GCHP (in place,
# now linked to /shared/gc/gpulib/v2; pre-fix exe kept as gchp.prefix). Then make the 3-hour test rundirs.
set -euo pipefail
G=/shared/gc/gpulib/v2; RC=/shared/gc/runs/classic_4x5; RG=/shared/gc/runs/gchp_c24; B=/shared/bench/gchp
apptainer exec -B /shared /shared/images/gcdeps-lsf.sif bash -euxc "
  export PATH=/opt/view/bin:/usr/local/bin:/usr/bin:/bin LD_LIBRARY_PATH=/opt/view/lib:/opt/view/lib64
  cd $RC/fixed/build && make -j\$(nproc) > make_verbose.log 2>&1 || { grep -n -B2 -A8 Error make_verbose.log | head -40; exit 1; }
  cp -f bin/gcclassic $RC/fixed/gcclassic && echo CLASSIC_REBUILD_OK"
[ -f $RG/gchp.prefix ] || cp -a $RG/gchp $RG/gchp.prefix
apptainer exec -B /shared /shared/images/gcdeps-ucx.sif bash -euxc "
  export PATH=/opt/view/bin:/usr/local/bin:/usr/bin:/bin LD_LIBRARY_PATH=/opt/view/lib:/opt/view/lib64
  cd $RG/build && cmake . -DGC_GPU_LIB=$G/libgcchemgpu.so > cmake_fix.log 2>&1 && grep -i 'GPU chemistry' cmake_fix.log
  make -j\$(nproc) > make_fix.log 2>&1 || { grep -n -B2 -A8 Error make_fix.log | head -40; exit 1; }
  cp -f bin/gchp $RG/gchp && readelf -d $RG/gchp | grep -iE "r(un)?path" && echo GCHP_REBUILD_OK"
for d in gt_unset gt_b1 gt_fma gt_hyb; do
  rm -rf $B/$d; rsync -a --exclude Restarts --exclude OutputDir --exclude 'GC*.log' --exclude allPEs.log --exclude stale $B/writetest_fix/ $B/$d/
  mkdir -p $B/$d/Restarts $B/$d/OutputDir
  cp -p $B/stock/OutputDir/geoschem_species_metadata.yml $B/$d/OutputDir/
  ln -s $B/stock/Restarts/GEOSChem.Restart.20190701_0000z.c24.nc4 $B/$d/Restarts/
  echo "20190701 000000" > $B/$d/cap_restart
done
ls $B/gt_hyb/Restarts; grep -A1 "^  verbose" $B/gt_hyb/geoschem_config.yml
echo FIX_BUILD_ALL_OK
