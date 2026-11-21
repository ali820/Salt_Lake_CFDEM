#!/bin/bash
# v6.2 链: init 完成 → 重建矩阵 → 审计 → 提交 → 完成分析
cd /path/to/cfdem
# 等 init
while squeue -u $USER -h -o "%j" 2>/dev/null | grep -q initv6; do sleep 240; done
sleep 30
# 校验 restart 都存在且 >40MB
for S in 1 2 3; do
  f=cases/bankSlope_v6_init_s$S/DEM/post/restart/liggghts.restart
  [ -f "$f" ] || { echo "FATAL: init s$S 无 restart"; exit 1; }
  sz=$(stat -c%s "$f"); [ "$sz" -lt 40000000 ] && { echo "FATAL: init s$S restart 过小 ($sz)"; exit 1; }
done
echo "init 全部合格, 重建矩阵..."
# 清旧 (1.8m 顶盖+漏料版) → 归档
mkdir -p _archive/v61_leak_2026-08-22
for c in cases/bankSlope_v6_T*/; do mv "$c" _archive/v61_leak_2026-08-22/ 2>/dev/null; done
# 重建 (不提交, 手动控制)
python3 - << 'PYEOF'
src=open('scripts/make_bankSlope_v6_matrix.py').read()
exec(src.split('cases = []')[0])
n=0
for T in ("Tf","Tm","Tt"):
    for U in ("U10","U20","U30"):
        for sd in ("s1","s2","s3"):
            build(f"bankSlope_v6_{T}_{U}_{sd}",T,U,sd); n+=1
for T in ("Tt","Tf"):
    build(f"bankSlope_v6_{T}_U20_s1_sd10",T,"U20","s1",scaleDrag=10); n+=1
print(f"重建 {n} 例")
PYEOF
# 补跑组
for S in s1 s2 s3; do
  c=cases/bankSlope_v6_Tt_U15_$S
  mkdir -p $c/CFD $c/DEM/post/restart
  SRC=cases/bankSlope_v6_Tt_U20_$S
  cp -r $SRC/CFD/0 $SRC/CFD/constant $SRC/CFD/system $c/CFD/ 2>/dev/null
  rm -rf $c/CFD/constant/polyMesh
  cp $SRC/DEM/in.liggghts_run $c/DEM/
  cp $SRC/DEM/post/restart/liggghts.restart $c/DEM/post/restart/
  cp $SRC/Allrun.sh $c/
  sed -i 's/Ubar            (2.0 0 0)/Ubar            (1.5 0 0)/; s/internalField   uniform (2.0 0 0)/internalField   uniform (1.5 0 0)/' $c/CFD/constant/fvOptions $c/CFD/0/U
  c2=cases/bankSlope_v6_Tt_U30L_$S
  mkdir -p $c2/CFD $c2/DEM/post/restart
  SRC2=cases/bankSlope_v6_Tt_U30_$S
  cp -r $SRC2/CFD/0 $SRC2/CFD/constant $SRC2/CFD/system $c2/CFD/ 2>/dev/null
  rm -rf $c2/CFD/constant/polyMesh
  cp $SRC2/DEM/in.liggghts_run $c2/DEM/
  cp $SRC2/DEM/post/restart/liggghts.restart $c2/DEM/post/restart/
  cp $SRC2/Allrun.sh $c2/
  sed -i 's/^endTime         10;/endTime         20;/' $c2/CFD/system/controlDict
done
# 粗糙壁面对
for T in Tt Tf; do
  c=cases/bankSlope_v6_${T}_U20_s1_rw
  mkdir -p $c/CFD $c/DEM/post/restart
  SRC=cases/bankSlope_v6_${T}_U20_s1
  cp -r $SRC/CFD/0 $SRC/CFD/constant $SRC/CFD/system $c/CFD/ 2>/dev/null
  rm -rf $c/CFD/constant/polyMesh
  cp $SRC/DEM/in.liggghts_run $c/DEM/
  cp $SRC/DEM/post/restart/liggghts.restart $c/DEM/post/restart/
  cp $SRC/Allrun.sh $c/
  sed -i 's/bottom  { type nutkWallFunction; value uniform 0; }/bottom  { type nutkRoughWallFunction; Ks uniform 0.025; Cs uniform 0.5; value uniform 0; }/; s/sides   { type nutkWallFunction; value uniform 0; }/sides   { type nutkRoughWallFunction; Ks uniform 0.025; Cs uniform 0.5; value uniform 0; }/' $c/CFD/0/nut
done
echo "补跑组+粗糙壁面对已建"
# 审计
python3 scripts/preflight_audit_v6.py > logs/preflight_v62.log 2>&1
if grep -q "审计结果: 0 个问题" logs/preflight_v62.log; then
  echo "审计全绿, 提交..."
  submitted=0
  for c in cases/bankSlope_v6_T*/; do
    name=$(basename "$c")
    echo "提交 $name"
    if ! sbatch --export=CASE="$name" scripts/run_bankSlope_v6.slurm; then
      echo "FATAL: sbatch 提交失败: $name; 已中止，后续算例未提交" >&2
      exit 1
    fi
    submitted=$((submitted + 1))
  done
  echo "提交完成: ${submitted} 个算例 $(date)"
else
  echo "FATAL: 审计未过, 未提交"; tail -8 logs/preflight_v62.log; exit 1
fi
