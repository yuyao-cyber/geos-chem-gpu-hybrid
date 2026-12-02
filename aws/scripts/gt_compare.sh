#!/bin/bash
#SBATCH -J gt_cmp -p cpubig -N 1 -o /shared/logs/gt_compare.%j.log
# 3-hour GCHP checks after the auto-reduce fix (1 node x 12 ranks, NX=2, 2019-07-01 00-03 UTC).
B=/shared/bench/gchp; P=/shared/pyenv/bin/python; C=/shared/gc/c1tools/gpulib/cmp_gchp_ckpt.py; F=Restarts/gcchem_internal_checkpoint
for d in gt_unset gt_b1 gt_fma gt_hyb; do echo "$d: cap_restart $(cat $B/$d/cap_restart)  ckpt $(ls -la $B/$d/$F 2>/dev/null | awk '{print $5}')  failures $(grep -a -c 'INTEGRATE RETURNED ERROR' $B/$d/GC.log)  per-step lines $(grep -a -c -E 'GC_HYB_GCHP: (rank|node solve)' $B/$d/GC.log)"; done
echo "### fixed exe, switch unset  vs  pre-fix exe, switch unset (writetest_fix, Nov 17)"; $P $C $B/gt_unset/$F $B/writetest_fix/$F | head -3
echo "### fixed exe, GC_BATCH_CHEM=1  vs  fixed exe, unset"; $P $C $B/gt_b1/$F $B/gt_unset/$F | head -3
$P /shared/scripts/envelope.py $B/gt_unset/$F $B/gt_fma/$F $B/gt_hyb/$F "fixed hybrid (2 V100) vs fixed stock, control = FMA rounding"
echo GT_COMPARE_DONE
