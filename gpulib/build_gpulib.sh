#!/bin/bash
# Build the GPU chemistry library libgcchemgpu.so for GEOS-Chem (GC_BATCH_CHEM=2/3).
#
# Needs the NVIDIA HPC SDK (nvfortran; tested with 24.7 + CUDA 12.5), e.g. inside
#   nvcr.io/nvidia/nvhpc:24.7-devel-cuda12.5-ubuntu22.04
# and gcc. No GPU is needed to build. Takes ~35 min (the generated Jacobian dominates).
#
# Usage:
#   KPP_DIR=/path/to/GCClassic/src/GEOS-Chem/KPP/fullchem  bash gpulib/build_gpulib.sh  [OUT_DIR]
#
#   KPP_DIR : the model tree's KPP/fullchem directory (must contain gckpp_Batch*.F90,
#             i.e. a geos-chem tree with the hybrid-chemistry changes)
#   OUT_DIR : where to put libgcchemgpu.so and nvrt/ (default: ./gpulib_out)
#   GPU_CC  : GPU architectures (default cc70,cc80,cc90 = V100, A100, H100)
#   CUDA_VER: CUDA version bundled with the HPC SDK to compile for (default 12.5; must be
#             named explicitly when building on a node without a GPU driver)
#   TP      : host CPU target (default haswell, so the library also runs on older nodes
#             than the one it was built on)
#
# Then build GEOS-Chem with  -DGC_GPU_LIB=$OUT_DIR/libgcchemgpu.so
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
K=${KPP_DIR:?set KPP_DIR to the model tree KPP/fullchem directory}
OUT=$(mkdir -p "${1:-./gpulib_out}" && cd "${1:-./gpulib_out}" && pwd)
CC_LIST=${GPU_CC:-cc70,cc80,cc90}; CUDA_VER=${CUDA_VER:-12.5}; TP=${TP:-haswell}
command -v nvfortran >/dev/null || { echo "nvfortran not found (NVIDIA HPC SDK)"; exit 1; }
nvfortran --version | head -2

SRC="gckpp_Precision gckpp_Parameters gckpp_JacobianSP gckpp_BatchFunction gckpp_BatchJacobian gckpp_BatchLinearAlgebra gckpp_BatchIntegrator"
B=$OUT/build; rm -rf "$B"; mkdir -p "$B" "$OUT/nvrt"; cd "$B"
for f in $SRC; do cp "$K/$f.F90" .; done
cp "$HERE/src/gc_gpu_batch_api.F90" "$HERE/src/gc_gpu_devinfo.c" .

# -r8 mirrors the model's -fdefault-real-8. NO -mp: the model brings libgomp.
FLAGS="-O2 -cpp -r8 -fPIC -tp=$TP -acc -gpu=$CC_LIST,cuda$CUDA_VER -Minfo=accel"
OBJS=""
for f in $SRC gc_gpu_batch_api; do
  echo "compiling $f.F90  ($(date +%T))"
  nvfortran $FLAGS -c $f.F90 -o $f.o > $f.minfo 2>&1 || { tail -20 $f.minfo; exit 1; }
  OBJS="$OBJS $f.o"
done
gcc -O2 -fPIC -c gc_gpu_devinfo.c -o gc_gpu_devinfo.o
nvfortran $FLAGS -shared -o "$OUT/libgcchemgpu.so" $OBJS gc_gpu_devinfo.o \
  -Wl,-soname,libgcchemgpu.so -Wl,-rpath,"$OUT/nvrt" -ldl

# Copy the NVIDIA runtime libraries next to the library, so the model can run
# without the HPC SDK installed (only the NVIDIA driver is needed at run time).
NV=$(cd "$(dirname "$(command -v nvfortran)")/../.." && pwd)   # e.g. /opt/nvidia/hpc_sdk/Linux_x86_64/24.7
for l in $(ldd "$OUT/libgcchemgpu.so" | awk '/=> \// {print $3}' | grep -F "$NV" || true); do cp -fL "$l" "$OUT/nvrt/"; done
for l in "$OUT"/nvrt/*.so*; do
  for d in $(ldd "$l" 2>/dev/null | awk '/=> \// {print $3}' | grep -F "$NV" || true); do
    [ -f "$OUT/nvrt/$(basename "$d")" ] || cp -fL "$d" "$OUT/nvrt/"
  done
done
nm -D "$OUT/libgcchemgpu.so" | grep -q " T gc_gpu_integrate_batch_dev" || { echo "missing API symbols"; exit 1; }
echo "BUILD_OK  $OUT/libgcchemgpu.so  (runtime libs in $OUT/nvrt)"
echo "Next: cmake ... -DGC_GPU_LIB=$OUT/libgcchemgpu.so"
