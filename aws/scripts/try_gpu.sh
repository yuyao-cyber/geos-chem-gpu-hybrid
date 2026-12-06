#!/bin/bash
#SBATCH -J try_gpu -N 1 --exclusive -o /shared/logs/try_gpu.%j.log
# Try GEOS-Chem Classic 14.7.1 with GPU chemistry: 4x5 fullchem, 1 day (2014-07-01), on one GPU node.
# Submit:  sbatch -p v100 /shared/scripts/try_gpu.sh                  (hybrid only, ~10 min)
#          sbatch -p v100 --export=ALL,CASES="off hyb" /shared/scripts/try_gpu.sh   (+ stock timing on the same node)
# env: CASES (default "hyb"), NDEV = GPUs to use (default 1), NTHREADS (default: all cores)
# Results: /shared/logs/try_gpu.<jobid>.log ; run dirs /shared/gc/runs/classic_4x5/try/<case>_<jobid>
if [ -z "${IN_CONTAINER:-}" ]; then exec apptainer exec --nv -B /shared,/var/spool/slurmd --env IN_CONTAINER=1 /shared/images/gcdeps-lsf.sif bash "$0"; fi
R=/shared/gc/runs/classic_4x5; G=/shared/gc/gpulib/v2; EXE=$R/fixed/gcclassic
F=GEOSChem.Restart.20140702_0000z.nc4; P=/shared/pyenv/bin/python
export PATH=/opt/view/bin:/usr/local/bin:/usr/bin:/bin
export LD_LIBRARY_PATH=/opt/view/lib:/opt/view/lib64:$G:$G/nvrt:/.singularity.d/libs
export OMP_NUM_THREADS=${NTHREADS:-$(nproc)} OMP_STACKSIZE=500m NV_ACC_CUDA_STACKSIZE=160000
ulimit -s unlimited
cd $R
echo "HOST $(hostname)  threads $OMP_NUM_THREADS  $(grep -m1 "model name" /proc/cpuinfo | cut -d: -f2)"
nvidia-smi -L | head -2
grep -A1 "autoreduce_solver:" geoschem_config.yml | tail -1 | grep -q "activate: false" || { echo "auto-reduce must be off"; exit 1; }
for c in ${CASES:-hyb}; do
  unset GC_BATCH_CHEM GC_GPU_NDEV GC_GPU_FRAC
  [ "$c" = hyb ] && export GC_BATCH_CHEM=3 GC_GPU_NDEV=${NDEV:-1}
  D=$R/try/${c}_${SLURM_JOB_ID}; mkdir -p $D
  rm -f Restarts/$F Restarts/HEMCO_restart.201407020000.nc OutputDir/*.nc4
  echo; echo "=== CASE $c   GC_BATCH_CHEM=${GC_BATCH_CHEM:-unset}  GPUs=${GC_GPU_NDEV:-0}   start $(date +%T)"
  T0=$(date +%s); $EXE > $D/GC.log 2>&1; rc=$?; T1=$(date +%s)
  cp -f Restarts/$F gcclassic_timers.json $D/ 2>/dev/null
  grep -a -E "^GC_GPU_CHEM: (nDev|selftest)|GPU selftest|GC_HYB_CHEM: using" $D/GC.log
  echo "exit code $rc   wall time $((T1-T0)) s   solver failures $(grep -a -c "INTEGRATE RETURNED ERROR" $D/GC.log)"
  grep -a -m1 "=> Gas-phase chem" $D/GC.log
  [ "$c" = hyb ] && $P /shared/scripts/envelope.py $R/artest/orig_ar0_bunset/$F $R/case_fma_c7i/$F $D/$F \
      "hybrid vs unmodified 14.7.1 (control = CPU FMA rounding build); pass = OUTSIDE=0" | head -3
done
echo TRY_GPU_DONE
