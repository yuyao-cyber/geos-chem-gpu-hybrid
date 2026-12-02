#!/bin/bash
#SBATCH -J ar_test -N 1 --exclusive -o /shared/logs/ar_tests.%j.log
# Classic 4x5 1-day (20140701-02) bit-identity tests vs UNMODIFIED GEOS-Chem 14.7.1.
# env: BUILD_ORIG=1 builds /shared/src_ref/GCClassic-14.7.1 -> $R/orig/gcclassic (once)
#      CASES="label,AR,BATCH ..."  label in {orig, cur, <dir under $R holding gcclassic>}; AR 0|1; BATCH unset|1|3
#      CMP="caseA:caseB ..."      pairs to compare (case name = label_arAR_bBATCH)
set -x
if [ -z "${IN_CONTAINER:-}" ]; then exec apptainer exec --nv -B /shared,/var/spool/slurmd --env IN_CONTAINER=1 /shared/images/gcdeps-lsf.sif bash "$0"; fi
R=/shared/gc/runs/classic_4x5; G=${GPULIB_DIR:-/shared/gc/gpulib}; F=GEOSChem.Restart.20140702_0000z.nc4; P=/shared/pyenv/bin/python
export PATH=/opt/view/bin:/usr/local/bin:/usr/bin:/bin
export LD_LIBRARY_PATH=/opt/view/lib:/opt/view/lib64:$G:$G/nvrt:/shared/gc/gpulib/nvrt:/.singularity.d/libs
export OMP_NUM_THREADS=$(nproc) OMP_STACKSIZE=500m NV_ACC_CUDA_STACKSIZE=160000
ulimit -s unlimited
echo "HOST $(hostname) threads $OMP_NUM_THREADS"; grep -m1 "model name" /proc/cpuinfo

if [ "${BUILD_ORIG:-0}" = 1 ] && [ ! -x $R/orig/gcclassic ]; then
  mkdir -p $R/orig/build && cd $R/orig/build && rm -rf ./*
  cmake /shared/src_ref/GCClassic-14.7.1 -DRUNDIR=$R/orig > cmake.log 2>&1 || { tail -30 cmake.log; exit 1; }
  make -j$(nproc) > make.log 2>&1 || { grep -n -B2 -A8 Error make.log | head -40; exit 1; }
  cp -f bin/gcclassic $R/orig/gcclassic && echo ORIG_BUILD_OK
fi

cd $R
cp -p geoschem_config.yml geoschem_config.yml.ar_backup
restore() { cp -p $R/geoschem_config.yml.ar_backup $R/geoschem_config.yml; }
trap restore EXIT
for spec in $CASES; do
  IFS=, read lab ar b <<< "$spec"
  case $lab in orig) EXE=$R/orig/gcclassic ;; cur) EXE=$R/gcclassic ;; *) EXE=$R/$lab/gcclassic ;; esac
  name=${lab}_ar${ar}_b${b}; D=$R/artest/$name; mkdir -p $D
  restore
  [ "$ar" = 1 ] && sed -i '/autoreduce_solver:/{n;s/activate: false/activate: true/}' geoschem_config.yml
  unset GC_BATCH_CHEM GC_GPU_NDEV GC_GPU_FRAC
  [ "$b" != unset ] && export GC_BATCH_CHEM=$b
  [ "$b" = 3 ] && export GC_GPU_NDEV=${NDEV:-1} GC_GPU_FRAC=${FRAC:-0.5}
  rm -f Restarts/$F Restarts/HEMCO_restart.201407020000.nc OutputDir/*.nc4
  echo "=== $name EXE=$EXE md5=$(md5sum $EXE | cut -c1-8) autoreduce=$(grep -A1 autoreduce_solver: geoschem_config.yml | tail -1 | xargs) GC_BATCH_CHEM=${GC_BATCH_CHEM:-unset} $(date +%T)"
  T0=$(date +%s); $EXE > $D/GC.log 2>&1; rc=$?; T1=$(date +%s)
  cp -f Restarts/$F gcclassic_timers.json $D/ 2>/dev/null
  echo "CASE $name rc=$rc elapsed=$((T1-T0)) s; $(grep -a -m1 -i "autoreduc" $D/GC.log | cut -c1-90)"
  tail -2 $D/GC.log
  grep -a -m2 -i -E "E R R O R|refus" $D/GC.log
done
restore
echo "########## COMPARISONS"
for pair in $CMP; do
  a=${pair%%:*}; b=${pair##*:}
  echo "--- $a  vs  $b"
  $P /shared/gc/compare_restarts.py $R/artest/$a/$F $R/artest/$b/$F | grep -E "Summary|^  (O3|OH|NO2|CO) " | head -6
done
echo AR_TESTS_DONE
