#!/bin/bash
#SBATCH -J build_fix -N 1 --exclusive -o /shared/logs/build_fix.%j.log
# Auto-reduce fix (stock KPP files untouched; batch path uses gckpp_Batch*):
#  1) GPU library from the Classic tree's batch sources -> /shared/gc/gpulib/v2/libgcchemgpu.so
#  2) GEOS-Chem Classic (unified fullchem_mod.F90) linked to it -> /shared/gc/runs/classic_4x5/fixed/gcclassic
set -euo pipefail
G0=/shared/gc/gpulib; G=$G0/v2; K=/shared/gc/GCClassic-14.7.1-hybrid/src/GEOS-Chem/KPP/fullchem
R=/shared/gc/runs/classic_4x5
mkdir -p $G/build $G/nvrt
cp -f $G0/nvrt/* $G/nvrt/
apptainer exec -B /shared /shared/images/nvhpc.sif bash -euxc "
  export PATH=\$(ls -d /opt/nvidia/hpc_sdk/Linux_x86_64/*/compilers/bin | head -1):\$PATH
  cd $G/build; rm -rf ./*
  SRC='gckpp_Precision gckpp_Parameters gckpp_JacobianSP gckpp_BatchFunction gckpp_BatchJacobian gckpp_BatchLinearAlgebra gckpp_BatchIntegrator'
  for f in \$SRC; do cp $K/\$f.F90 .; done; cp $G0/src/gc_gpu_batch_api.F90 $G0/src/gc_gpu_devinfo.c .
  md5sum *.F90 *.c > SOURCES.md5
  FLAGS='-O2 -cpp -r8 -fPIC -tp=haswell -acc -gpu=cc70,cc80,cc90,cuda12.5 -Minfo=accel'
  OBJS=''
  for f in \$SRC gc_gpu_batch_api; do echo \"FC \$f \$(date +%T)\"; nvfortran \$FLAGS -c \$f.F90 -o \$f.o > \$f.minfo 2>&1 || { tail -20 \$f.minfo; exit 1; }; OBJS=\"\$OBJS \$f.o\"; done
  gcc -O2 -fPIC -c gc_gpu_devinfo.c -o gc_gpu_devinfo.o
  nvfortran \$FLAGS -shared -o libgcchemgpu.so \$OBJS gc_gpu_devinfo.o -Wl,-soname,libgcchemgpu.so -Wl,-rpath,$G/nvrt -ldl
  cp -f libgcchemgpu.so $G/libgcchemgpu.so
  nm -D $G/libgcchemgpu.so | grep ' T gc_gpu_'
  echo GPULIB_V2_OK"
apptainer exec -B /shared /shared/images/gcdeps-lsf.sif bash -euxc "
  export PATH=/opt/view/bin:/usr/local/bin:/usr/bin:/bin LD_LIBRARY_PATH=/opt/view/lib:/opt/view/lib64
  mkdir -p $R/fixed/build; cd $R/fixed/build; rm -rf ./*
  cmake /shared/gc/GCClassic-14.7.1-hybrid -DRUNDIR=$R/fixed -DGC_GPU_LIB=$G/libgcchemgpu.so > cmake.log 2>&1
  grep -i 'GPU chemistry\|CMake Error' cmake.log || true
  make -j\$(nproc) > make.log 2>&1 || { grep -n -B2 -A8 Error make.log | head -40; exit 1; }
  cp -f bin/gcclassic $R/fixed/gcclassic
  readelf -d $R/fixed/gcclassic | grep -i -E 'rpath|runpath'
  echo CLASSIC_FIXED_OK"
