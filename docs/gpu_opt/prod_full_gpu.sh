#!/bin/bash
# ============================================================================
# GIGALES IMEX —— 全设备（everything on GPU）生产启动脚本
#
#   速度 1.31 s/step · 显存 15.9 GB/卡 · util 93%
#   （对比 host 路径 1.69 s/step / 8.0 GB / 74%，实测 −22.5%）
#
# 前提：树 ~/gigales_imex_gpu_full（= bench_s3 + device solve + device filter）
# 用法：prod_full_gpu.sh TAG TEND NP CFIRST GPU [ROOT]
#   TAG    : 输出目录后缀 / 日志名
#   TEND   : 终止时间（秒）
#   NP     : MPI rank 数（= 每卡 rank 数 × 卡数）
#   CFIRST : 第一个 rank 的起始核号（GPU0↔socket0: 4；GPU1↔socket1: 28）
#   GPU    : 第一块卡号（RANK_GPUS 会按 NP 复制）
# ============================================================================
set -euo pipefail
TAG=${1:?}; TEND=${2:?}; NP=${3:?}; CFIRST=${4:?}; GPU=${5:?}
ROOT=${6:-/home/hang/gigales_imex_gpu_full}

# ---- 关键：CUDA 分配器池。0.35 GiB 在设备态下会把性能打回 2.78 s/step ----
export JULIA_CUDA_SOFT_MEMORY_LIMIT=4GiB
# ---- 三个设备开关（缺一不可，见 GIGALES_GPU_OPT_REPORT.md §11）----
export JEXPRESSO_STATE_DEV=1          # 状态/rhs/f_imp 常驻 device
export JEXPRESSO_SCHUR_DEV_SOLVE=1    # Schur 求解 device 进/出（B/setup/recover/dst）
export JEXPRESSO_FILTER_GPU=1         # 滤波整链 device
# ---- 生产物理配置（与已验证的 host 配置一致）----
export DBG_W2_BUDGET=false
export DBG_RESTART=20
export JEXPRESSO_RHS_GPU_TIME=0

exec bash /home/hang/gigales_imex_runs/bench_opt.sh "$TAG" "$TEND" "$NP" "$CFIRST" "$GPU" "$ROOT"
