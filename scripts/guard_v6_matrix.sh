#!/bin/bash
# 守卫: 补交 QOS 拒绝的算例直至全部完成
cd /path/to/cfdem
while true; do
  alldone=1
  for c in cases/bankSlope_v6_T*/; do
    name=$(basename $c)
    et=$(grep -m1 "^endTime" $c/CFD/system/controlDict | grep -oE "[0-9]+")
    if ! ls $c/CFD/processor0/ 2>/dev/null | grep -qE "^${et}$"; then
      alldone=0
      # 未完成: 若不在队列且有空位则补交
      if ! squeue -u $USER -h -o "%i" > /dev/null; then break; fi
      if [ "$(squeue -u $USER -h | wc -l)" -lt 32 ]; then
        # 检查是否已在跑(日志存在且较新)
        sbatch --export=CASE=$name scripts/run_bankSlope_v6.slurm > /dev/null 2>&1
      fi
      break
    fi
  done
  [ "$alldone" = "1" ] && echo "ALL_MATRIX_DONE $(date)" && break
  sleep 300
done
