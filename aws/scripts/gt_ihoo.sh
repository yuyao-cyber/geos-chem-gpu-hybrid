#!/bin/bash
#SBATCH -J gt_ihoo -p cpubig -N 1 -o /shared/logs/gt_ihoo.%j.log
/shared/pyenv/bin/python /shared/scripts/gt_ihoo.py
echo GT_IHOO_DONE
