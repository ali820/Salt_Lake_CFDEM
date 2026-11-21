#!/bin/bash
# 终版矩阵完成 → 全分析 → 通知
cd /path/to/cfdem
while true; do
  sleep 600
  running=$(squeue -u $USER -h -o "%j" | grep -c bsv6)
  [ "$running" -eq 0 ] && break
done
sleep 60
if ! python3 scripts/analyze_v6_matrix.py > logs/analyze_v6_final.log 2>&1; then
  echo "=== FATAL: 终版矩阵分析失败 $(date) ===" >> logs/analyze_v6_final.log
  tail -30 logs/analyze_v6_final.log >&2
  exit 1
fi
echo "=== 终版矩阵分析完成 $(date) ===" >> logs/analyze_v6_final.log
tail -30 logs/analyze_v6_final.log
