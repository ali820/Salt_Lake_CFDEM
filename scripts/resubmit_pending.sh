#!/bin/bash
# 待队列空位补交被 QOS 拒绝的 3 个补跑算例
PENDING="bankSlope_v6_Tt_U30L_s2 bankSlope_v6_Tt_U15_s3 bankSlope_v6_Tt_U30L_s3"
for c in $PENDING; do
  while [ "$(squeue -u $USER -h | wc -l)" -ge 32 ]; do sleep 300; done
  # 若该算例已在运行或已完成则跳过
  done_flag=$(ls /path/to/cfdem/cases/$c/CFD/processor0/ 2>/dev/null | grep -cE "^(10|20)$")
  [ "$done_flag" -gt 0 ] && continue
  sbatch --export=CASE=$c /path/to/cfdem/scripts/run_bankSlope_v6.slurm
  sleep 5
done
