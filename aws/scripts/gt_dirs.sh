#!/bin/bash
#SBATCH -J gtdirs -N 1 -o /shared/logs/gt_dirs.%j.log
set -euo pipefail
B=/shared/bench/gchp
for d in gt_unset gt_b1 gt_fma gt_hyb; do
  rm -rf $B/$d; rsync -a --exclude Restarts --exclude OutputDir --exclude 'GC*.log' --exclude allPEs.log --exclude stale $B/writetest_fix/ $B/$d/
  mkdir -p $B/$d/Restarts $B/$d/OutputDir
  cp -p $B/stock/OutputDir/geoschem_species_metadata.yml $B/$d/OutputDir/
  ln -s $B/stock/Restarts/GEOSChem.Restart.20190701_0000z.c24.nc4 $B/$d/Restarts/
  echo "20190701 000000" > $B/$d/cap_restart
done
ls $B/gt_hyb/Restarts; grep -A1 "^  verbose" $B/gt_hyb/geoschem_config.yml
echo GT_DIRS_OK
