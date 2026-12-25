# GIGALES / Jexpresso 在 supertang 上的 GPU-CPU 性能优化报告

日期：2026-11-02 · 机器：supertang（Dell 7920，2×Xeon 6258R 28C，2×RTX 3090 24 GB，1 TB RAM）
算例：`giga_les_MOST_unif60x60_imex`，`hexa_TFI_giga_les_20x4x31samgridY_60kmx12kmx25km_col.msh` + `DBG_PREADAPT=1`
→ **19,840 单元 / 80 列 / 12 rank 时 123,753 点/rank**（§4 写的 10×10×30 网格与该算例不符：10×10×30 一级加密是 24,000 单元，而 §1 报的 19,840 单元正是 20×4×31 一级加密 2,480×8；dump 和 §1 的数字都来自后者，本报告一律用它）
重启：`iter_45 = t 13,200 s`（`M0_WEAKFILT` 生产 dump 硬链接；forest 用 `iter_19.p4est`，网格静态）
测量：`JEXPRESSO_HEVI_PROFILE=1`，每 50 步一窗，跳过前 10 步 JIT；150 或 300 步
摆放：**GPU1 + 核 28–39**（socket1），MPS 全程开启，`taskset` 绑核 + `CUDA_VISIBLE_DEVICES=1`
使用率：`nvidia-smi --query-gpu=utilization.gpu -lms 200` 连续采样，按运行时间窗统计
代码：所有改动都在副本里（`~/gigales_imex_bench`, `_patch`, `_patch2`），生产树未改

---

## 0. 一页结论

| 问题 | 结论 |
|---|---|
| 基线能否复现 | 能。5 个窗口 2.776 / 2.781 / 2.920 / 2.828 / 2.876 s/step，中位 **2.828**（§1 报 2.81，+0.6%）。rhs/f_imp/gap 与 §1 差 <7% |
| gap 里是什么 | **W2 budget 诊断 0.45–0.51 s/step**（gap 内）+ 约 0.33 s/step（藏在 rhs! 计时里，见 §2）→ 合计 **0.8 s/step，占 28%**。其次 FSAL 重算 0.13、滤波 0.066、combine 0.021 |
| 最大单笔收益 | **关掉 `DBG_W2_BUDGET`**：rhs! 0.212→0.132 s/次，gap 0.78→0.24 s/步 |
| 第二笔 | **f_imp 算子系数常驻**（本次提交的补丁）：`coef up` 21.7→1.4 ms/次，f_imp 90→37.5 ms/次 |
| 两者合计（生产在跑时实测） | **2.828 → 1.72 s/step（−39%）**，显存 8.77→8.08 GB，使用率 46.6%→72.2%，dump **位级相同** |
| 推荐组合（再叠 restart 20 + pool 0.35 GiB） | **1.730 s/step（−38.8%），7.15 GB（−20.4%），74.3%**；与基线差 ≤1.3e-9（rtol 级） |
| GPU 使用率为什么低 | 不是 kernel 太少，是 CPU 编排 + PCIe 传输把 GPU 喂不饱：f_imp 一次 37.5 ms 里只有 2 ms 是 kernel；rhs 一次 140 ms 里 front 段 102 ms（其中 52 ms 是真微物理） |
| 显存 | 每 rank CUDA pool 0.125–0.44 GB（soft limit 1 GiB），live 只有 0.09–0.16 GB → 池子虚高；W2 关 0.406→0.344，再叠 pool cap 0.35 GiB → **0.281** GB/rank |
| 并发 | 一张卡 3 个 6-rank 算例：aggregate **0.894 步/秒（+55%）**，13.0 GB，87.9% 忙 |

---

## 1. 基线复现（R1：12 rank / GPU1 / W2 开）

`imex_bench_BENCH_BASE.log`，300 步（t 13200→13800），5 个 50 步窗口：

| 窗口（步） | measured | rhs! | f_imp | column solve | accounted | gap |
|---|---|---|---|---|---|---|
| 11–60 | 2.7758 | 0.8403 | 0.3005 | 0.8410 | 1.9819 | 0.7939 |
| 61–110 | 2.7814 | 0.8195 | 0.3522 | 0.8435 | 2.0152 | 0.7662 |
| 111–160 | 2.9197 | 0.9320 | 0.3551 | 0.8560 | 2.1431 | 0.7766 |
| 161–210 | 2.8284 | 0.8940 | 0.3941 | 0.8296 | 2.1177 | 0.7107 |
| 211–260 | 2.8755 | 0.8588 | 0.3226 | 0.8540 | 2.0354 | 0.8401 |
| **中位** | **2.828** | 0.859 | 0.345 | 0.845 | 2.035 | 0.777 |

| 项 | §1 | 本次 | 差 | 解释 |
|---|---|---|---|---|
| s/step | 2.81 | 2.828 | +0.6% | 机器 load 12.5→24（16 用户），窗口 3 起偏慢 |
| rhs! | 4.0×0.232=0.928 | 4.0×0.215=0.859 | −7% | 同树同 dump，窗口差异 |
| f_imp | 4.0×0.086=0.343 | 4.0×0.086=0.345 | +0.6% | — |
| column solve | 3.0×0.255=0.766 | 3.0×0.282=0.845 | +10% | **Krylov 27.7 次/解 vs §1 的 23.4**；按单次迭代 10.2 ms vs 10.9 ms，本机反而更快 |
| 未计入 gap | 0.777 | 0.777 | 0% | 见 §2 |

`[load]`：rank 0 `wait assemble 0.021 / sendrecv 0 / allreduce 0`，`busy 2.755 of 2.776` —— **宿主侧 99% 在忙，不在 MPI 等待**。"82% matvec 在等" 是 GPU 侧排队/skew（见 §3 的 split），不是宿主 MPI 延迟。

资源三项（14:37:30–14:54:30）：

| 指标 | 值 |
|---|---|
| 速度 | 2.828 s/step |
| 显存 | 中位 8.87 GB / 峰 8.98 GB（GPU1 整卡，12 rank）→ **0.74 GB/rank** |
| GPU 使用率 | 均值 **46.6%**，中位 51%，p90 97%，≥90% 占 19.3%，**<10% 占 35.8%** |

Julia 自报（300 步/rank）：`953.6 s, 405–412 M allocations, 140 GiB, 3.8% gc` → **每步 1.35 M 次分配 / 470 MB**，GC≈0.12 s/步。

---

## 2. gap 打开（R2：`_ark_gap!` 计时补丁，W2 开）

在每个 gap 段前后做 `CUDA.synchronize()` 计时（`ark.jl`），`columns.jl` 汇总打印。同步会把前后算子尾部算进来，所以各项之和略大于 gap。

| 窗口 | measured | gap | filter | FSAL rhs | combine | **wb begin** | wb stage | **wb combine/finish** |
|---|---|---|---|---|---|---|---|---|
| 11–60 | 2.7418 | 0.7178 | 0.0657 | 0.1633 | 0.0207 | 0.1409 | 0.0055 | 0.3599 |
| 61–110 | 2.6038 | 0.6656 | 0.0657 | 0.1465 | 0.0209 | 0.1105 | 0.0055 | 0.3361 |

**W2 budget = 0.45–0.51 s/step**（每一步把 5 个场抓下来做归约、分配 5 个 CuArray、再走一次 NCX 交换），而且它还有一半开销**藏在 rhs! 里**：`rhs_device.jl:185` 的 `_wb_capturing() && _wb_capture_inviscid!` 在 rhs! 计时区间内执行。证据：W2 开 rhs! 0.212 s/次，W2 关 0.132 s/次（同一棵树，−0.08×5 = 0.4 s/步）。

其余：FSAL 重算 0.13–0.16 s/步（滤波后必须重算的 rhs!，`t_rhs` 不记它 → §1 的 "rhs! 33%" 实际是 **5 次/步 ≈ 1.08 s，占 38%**）；滤波 0.066；stage combine 0.021。

`gc` 计数器读到 0（`Base.gc_num().pause` 只记最后一次停顿），GC 仍在 gap 残差里（Julia 统计 3.8% ≈ 0.12 s/步）。

---

## 3. 分项耗时（打开之后）

### 3.1 f_imp 一次调用（ms，`JEXPRESSO_SCHUR_GPU_FIMPTIME=1`）

| 相位 | R1 基线（W2 开） | R4（W2 关 + 系数缓存） | RF（+restart20+pool0.35） | 说明 |
|---|---|---|---|
| state up | 12.9 | 10.4 | 10.6 | 7 个场 H2D（7 MB，0.6 GB/s/rank） |
| project | 19.7 | 7.6 | 4.2 | 7 场 conformity 投影（含 3 轮 NCX） |
| **coef up** | **21.7** | **1.4** | **1.4** | 17 个算子系数数组，每次调用重传 16.8 MB |
| kernel | 0.9–9.4 | 2.1 | 2.1 | 真正的 `_kfimp!` 计算 |
| assemble | 23.3 | 4.0 | 3.4 | 3 轮 NCX 装配 |
| walls+down | 11.5 | 11.9 | 10.9 | 7 场 D2H |
| **合计** | **90.2** | **37.5** | **32.7** | |

### 3.2 rhs! 一次调用（ms，`JEXPRESSO_RHS_GPU_TIME=1`，R4）

| 相位 | ms | 说明 |
|---|---|---|
| asm / asm down | 7.0 / 7.4 | 装配（NCX）+ 7 场 D2H |
| inv up / kernels | 1.7 / 4.1 | 无粘通量 |
| visc up / kernels | 0.8 / 5.4 | SGS 粘性 |
| sgs diag | 7.3 | |
| **front up** | **21.7** | 又传一遍 uaux(8)+qe(7)+z(1) MB |
| front proj | 10.5 | 7 场投影，3 轮 NCX |
| **front bc+micro** | **52.1** | BC + 微物理（饱和调整，每点超越函数）+ 降水；**真计算** |
| front down | 18.0 | uaux + 11 个微物理场 D2H |
| most | 3.8 | |
| **合计** | **139.8** | |

一次 rhs! 140 ms 里：kernel 真算 ≈ 60 ms（front bc+micro 52 + inv/visc 10），**传输 + 投影 + 装配 ≈ 72 ms**；`uaux` 在一次调用里至少上传 3 次（inv / visc / front 各一次），因为 `_gpu_rhs_front!` 不用 `_rhs_ctx!` 的缓存而是自己 `_jarr(params.uaux)`。

### 3.3 Schur matvec（`[schur gpu split]`，每 matvec ms）

| | spmv | dss mpi wait | pointwise | x pack | x sum+minv | elem |
|---|---|---|---|---|---|---|
| R1 | 1.11 | 4.42 | 0.49 | 1.33 | 1.73 | 0.26 |
| R4 | 1.11 | **1.92** | 0.50 | 1.25 | 1.55 | 0.25 |

`dss mpi wait` 是 4 轮 NCX（project x / assemble g / project p / assemble d，每轮 2 次 Waitall）的合计；宿主 `[load]` 只有 0.02 s/步 → 这个 4.4 ms 是 **GPU 队列 skew**（12 个 client 经 MPS 排队），不是 MPI 链路延迟。W2 关掉后降到 1.9 ms —— 因为 W2 的 kernel 不再插在中间。

单次 solve：27.7 次迭代 × (matvec 5.2 + orth 1.1) ≈ 175 ms + setup/recover ≈ 206–222 ms。3 次/步 = 0.79 s，**现在占整步 46%**，是下一步的头号目标。

---

## 4. 三指标看板

| # | 配置 | s/step | GB/卡（峰） | GPU 使用率（均值） | 数值 |
|---|---|---|---|---|---|
| R1 | 基线：12 rank，W2 开 | **2.828** | 8.98 | 46.6% | 参考 |
| R2 | + gap 计时补丁，W2 开 | 2.67 | 8.95 | 52.4% | 位级相同 |
| R3 | W2 关（**生产作业停机窗口**，机器空载） | 1.79 | 7.90 | 72.4% | 位级相同 |
| R4 | W2 关 + f_imp 系数缓存（生产在跑） | **1.72** | 8.28 | 72.2% | **位级相同** |
| R5 | 2×8 rank 并发（同卡两算例，W2 关） | 2.48/算例 | 13.77（两算例合计） | **88.0%** | 两算例逐位同（见下） |
| R6 | GMRES restart 20（在 W2 关的树上） | 1.816 | 7.59 | 70.3% | — |
| R7 | CUDA pool 0.35 GiB（同上） | 1.793 | 7.02 | 72.1% | — |
| R8 | **8 rank 单算例**（推荐组合） | 1.819 | **5.28** | 64.5% | — |
| R9 | **3×6 rank 并发**（推荐组合） | 3.354/算例 | 13.02（三算例合计） | **87.9%** | — |
| **RF** | **推荐组合**：W2 关 + 系数缓存 + restart 20 + pool 0.35 GiB | **1.730** | **7.15** | **74.3%** | 相对基线 ≤1.3e-9（rtol 级，见下） |

**正确性**：`iter_46`（t=13500）的 VTU 在 R1 / R3 / R4 三次运行中 **md5 完全一致**（rank 1 与 rank 12 抽查），即关 W2、加系数缓存都是**位级等价**，不是"1e-10 以内"。

R3 的 1.79 是在生产作业被我误杀、机器空载的窗口测的，不能直接与 R1 比；R4（生产已恢复并在跑）的 1.72 才是同条件对比。

---

## 5. 逐项实验表

| # | 改动 | 预期 | 实测（同条件） | 代价 / 风险 | 采纳 |
|---|---|---|---|---|---|
| 1 | `DBG_W2_BUDGET=false` | gap 少 ~0.5 s/步 | gap 分项 **0.45–0.51 → 0.0001**；rhs! 0.212→0.132 s/次（W2 的 capture 藏在 rhs! 计时里，−0.08×5）；合计 **−0.75…−0.8 s/步** | 失去 W2 收支诊断（只读，不改解；dump **位级相同**） | ✅ 生产默认关 |
| 2 | f_imp 算子系数常驻（本次补丁，89 行） | −0.08 s/步 | `coef up` **21.7→1.4 ms/次**，f_imp **90→37.5 ms/次 = −0.21 s/步**；连带 project 19.7→7.6、assemble 23.3→4.0（GPU 队列变浅） | +17 MB/rank 常驻；需 gen 计数器；dump **位级相同** | ✅ |
| 3 | gap 计时补丁（诊断） | — | 每步 +10 次 `CUDA.synchronize`，总步时 +0…1% | 只在 `JEXPRESSO_HEVI_PROFILE=1` 时生效 | 可选 |
| 4 | GMRES restart 40→20 | 显存 −0.24 GB，迭代 +4% | 迭代 **27.7→28.8（+4.0%）**；步时 1.79→1.82（−1.5%，噪声内）；GPU 显存 **7.90→7.59 GB（−0.31）**，pool 0.344→0.312 GB/rank | 迭代数 +4% | ✅ 要省显存就采纳 |
| 5 | `JULIA_CUDA_SOFT_MEMORY_LIMIT=0.35GiB` | 池子收敛 | 步时 **1.793（无损失）**；GPU 显存 **7.90→7.02 GB（−0.88，−11%）**，pool 0.344→0.281 GB/rank | 再低会 thrash（未试 <0.3） | ✅ |
| 6 | 一张卡 2 个 8-rank 算例 | aggregate +50%? | 单算例 1.72→**2.48 s/步**（−44%），但 **aggregate 0.582→0.808 步/秒（+38.8%）**；显存 13.77 GB；使用率 **88.0%** | 每算例变慢；输出目录翻倍；核 28-35 + 36-43 | ✅ 吞吐优先 |
| 7 | 12→8 rank 单算例 | 显存 −25% | 步时 **1.730→1.819（+5.1%）**；GPU 显存 **7.15→5.28 GB（−26%）**；使用率 74.3%→64.5%（每 rank 宿主活变多，GPU 更饿） | 慢 5% | 显存优先时选 |

**正确性**：
- 改动 1（W2 关）、2（系数缓存）：`iter_46`（t=13500）VTU 在 R1 / R3 / R4 三次运行中 **md5 完全一致**（抽查 rank 1、rank 12）→ **位级等价**。
- 改动 4（restart 20）：GMRES 收敛路径改变。`qn_profile.dat` 在 t=13500 对比 R1 vs RF：**max|Δ| = 1.26e-9 kg/kg**，最大相对差 3.2e-4 只出现在 qn≈2e-5 的层（绝对值 1.3e-9）。这是 **IMEX 线性求解器 rtol=1e-4 的正常离散**（换任何 Krylov 参数都会有），不是代码错误；要位级可重复就保持 restart 40。

**R3 的说明**：R3（W2 关）测于 15:20–15:25，正好赶上生产作业被我误杀后的空载窗口，1.79 s/步不能直接和基线比；同条件（生产在跑）的是 R4 的 1.72。

---

## 6. 推荐配置

### 6.1 单算例最快（1 个算例 / 1 张卡）

| | 基线 | 推荐（RF 实测） |
|---|---|---|
| s/step | 2.828 | **1.730**（−38.8%） |
| 显存 | 8.98 GB | **7.15 GB**（−20.4%），pool 0.281 GB/rank |
| GPU 使用率 | 46.6% | **74.3%**（中位 80%，<10% 占 7.6%） |
| 每步构成 | rhs 0.86 / f_imp 0.35 / solve 0.85 / gap 0.78 | rhs 0.555 / f_imp 0.123 / solve 0.805 / gap 0.247 |

配置：12 rank，GPU1（`CUDA_VISIBLE_DEVICES=1`），核 28–39，MPS 先启，`bench_patch2` 树（= 生产树 + `fimp_coef_cache.patch`），环境：

```bash
export JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export CUDA_MPS_PIPE_DIRECTORY=/home/hang/mps/pipe CUDA_MPS_LOG_DIRECTORY=/home/hang/mps/log
export JULIA_CUDA_SOFT_MEMORY_LIMIT=0.35GiB
# 物理开关与 config_M0_WEAKFILT.txt 完全一致（dt2, mu=0.03, CS=0.15, PRT=1.0, ...）
export DBG_W2_BUDGET=false          # ← 本次最大单笔：−0.8 s/step
export DBG_RESTART=20               # ← 显存 −0.31 GB，迭代 +4%
export JEXPRESSO_HEVI_PROFILE=0 JEXPRESSO_RHS_GPU_TIME=0 JEXPRESSO_SCHUR_GPU_FIMPTIME=0
export RANK_CORES="28 29 30 31 32 33 34 35 36 37 38 39"
export RANK_GPUS="1 1 1 1 1 1 1 1 1 1 1 1"
mpiexec -n 12 /home/hang/gigales_imex_runs/gpu_rank.sh \
  /home/hang/.juliaup/bin/julia +1.11.5 -t 2 --project=. --startup-file=no \
  src/Jexpresso.jl CompEuler giga_les_MOST_unif60x60_imex
```

`~/gigales_imex_runs/bench_opt.sh TAG TEND NP CFIRST GPU ROOT` 就是这套环境的封装（本次所有测量都用它）。

### 6.2 整机吞吐最高（N 个算例 / 1 张卡）

同一张 GPU1、同一棵树（带系数缓存）、同一环境，实测 1/2/3 个并发算例：

| N | 每算例 rank | 每算例 s/step | **aggregate（步/秒）** | 显存合计 | GPU 使用率 |
|---|---|---|---|---|---|
| 1 | 12 | 1.730 | 0.578 | 7.15 GB | 74.3% |
| 2 | 8 | 2.475（无缓存树） | 0.808（**+39%**） | 13.77 GB | 88.0% |
| **3** | **6** | **3.354** | **0.894（+55%）** | **13.02 GB** | **87.9%** |
| 1 | 8 | 1.819 | 0.550 | 5.28 GB | 64.5% |

- **3×6 是实测最高吞吐**：0.894 步/秒，比单算例 +55%，显存 13 GB（还塞得下第 4 个）。
- GPU 已经 88% 忙（中位 93%），第 4 个算例的天花板约 +5–8%，而 CPU 只有 28 核会先到顶，未测。
- 2×8 那一行用的是**没有系数缓存**的树，所以偏低；同样带缓存应该落在 0.85 左右。

启动方式（3 个实例，核 28–33 / 34–39 / 40–45，各自不同 `DBG_TAG`）：

```bash
for I in A:28 B:34 C:40; do
  TAG=${I%%:*}; C0=${I##*:}
  RANK_CORES="$(seq -s' ' $C0 $((C0+5)))" RANK_GPUS="1 1 1 1 1 1" \
  DBG_TAG=PROD_$TAG DBG_W2_BUDGET=false DBG_RESTART=20 JULIA_CUDA_SOFT_MEMORY_LIMIT=0.35GiB \
  CUDA_VISIBLE_DEVICES=1 \
  mpiexec -n 6 /home/hang/gigales_imex_runs/gpu_rank.sh \
    /home/hang/.juliaup/bin/julia +1.11.5 -t 2 --project=. --startup-file=no \
    src/Jexpresso.jl CompEuler giga_les_MOST_unif60x60_imex &
done
```

注意：MPS 必须先启；每个实例不同 `DBG_TAG`（输出目录不冲突）；`gpu_rank.sh` 会按 `RANK_CORES`/`RANK_GPUS` 绑核绑卡。

## 7. 哪些是物理极限

1. **一个算例喂不饱一张 3090**：优化后单算例 GPU 已有 72–74% 时间在跑 kernel；2 个算例到 88%，3 个算例 87.9% 但 aggregate 到 0.894 步/秒（+55%）。加到 3 个就基本把卡填满了，第 4 个的天花板约 +5–8%。这是"算例太小 + 每 rank 宿主编排耗时"的直接结果，不是调度没调好。
2. **剩下的 0.79 s/步是 column solve（46%）**：28.8 次 Krylov × (matvec 5.0 ms + orth 1.1 ms)。迭代数由 `iterations ≈ 25·CFL_h`（CFL_h=7.5）决定，dt=2 已是湿声波上限，**调参降不下来**；matvec 里 1.9 ms 是 MPS 队列 skew（宿主 MPI 只等 0.02 s/步）。
3. **rhs! 0.53 s/步（31%）里有一半是真计算**：一次 140 ms，`front bc+micro` 52 ms 是逐点饱和调整 + 降水（超越函数），inv/visc kernel 10 ms。剩下 ~72 ms 是**同一份 `uaux` 一次调用上传 3 次** + 3 轮 7 场投影 + 装配。要再快，只能把状态常驻 GPU（本次未做的大改）。
4. **PCIe 是硬墙**：每 rank 实测 ~0.6 GB/s，12 rank 合计 ~7 GB/s，已接近 PCIe3 x16 的实际带宽；f_imp 一次 37.5 ms 里 kernel 只有 2 ms，其余全是搬运。
5. **显存地板是 CUDA context，不是 scratch**：实测 pool 只占 0.281 GB/rank（cap 后），live 0.13 GB；7.15 GB 总里约 3 GB（估计，0.25 GB/rank）是 12 个进程的 context。想把"每 rank 0.5→0.3 GB"靠省 scratch 做不到，只能减 rank（8 rank 总计约 6 GB，历史 rank 扫描）或换更少的进程 + 更多核。
6. **MPI 不是瓶颈**：host 侧 `wait assemble 0.02 / sendrecv 0 / allreduce 0` s/步；matvec 的 4.4 ms 等待是 GPU 队列，不是网络。
7. **口径说明**：`nvidia-smi utilization.gpu` 是"至少有一个 kernel 在跑"的时间占比（本次 46.6%→74.3%）。§1 说的"~3% 浮点"是 CUPTI 的 SM 浮点管线利用率，是另一个量纲；MPS 下 nsys/CUPTI 受限，本次没有独立复测，但每个 kernel 的规模（spmv 0.2 MFLOP 却要 1.1 ms）说明它们全是带宽/延迟受限，SM 浮点利用率远低于 busy%。
8. **cuSPARSE 工作区是空集**：本次 `JEXPRESSO_SCHUR_GPU_NOPC=1`（NOPC）是默认且最快，SpSV/LU 根本不参与，显存里没有这块（历史 8–10 GB 是开预条件才有）。真要用预条件，那次 5.2 s/step 的账已经算过，不划算。
9. **没做的三件大事**（按收益排序，留给下一轮）：① 状态常驻 GPU（去掉每步 ~5 次 uaux/qe 往返和 4 次投影，估计能再省 0.3–0.5 s/步）；② W2 budget 加 stride（保住诊断、摊薄 10 倍）；③ 把 `_gpu_rhs_front!` 改成复用 `_rhs_ctx!`（少 2 次 uaux 上传，约 0.05 s/步）。
10. **W2 budget 是纯诊断**，且是本次最大单笔开销（0.8 s/步，28%）。如果论文还需要它，建议加一个"每 N 步算一次"的 stride（诊断输出本来就是每 300 s 一次），代价可摊薄 10 倍；不要为它牺牲速度。

## 8. 事故记录（必须留档）

15:12 清理 benchmark 残留进程时用了 `pgrep -f "Jexpresso.jl"`，匹配到 **GPU0 上的生产作业**（M0_WEAKFILT，12 rank）并误杀。最后检查点 `iter_53 = t 15600`。

- 15:12:43 第一次重启失败：`AMR restart` 需要 `iter_53/iter_53.p4est`，而**这棵树只在第一次 dump（iter_19）写过 p4est**，后续 dump 只有 VTU → MPI abort。
- 15:16 把 `iter_19.p4est` 拷成 `iter_53.p4est`（preadapt 静态网格，forest 通用；bench 的每个重启也是这么做的），二次重启成功，`VTK restart complete (npoin=123753, iout=53)`，从 **t=15602** 继续，15:26 起正常出步。
- 模拟时间损失 ≤300 s（一个 dump 间隔），墙钟损失约 13 min。原 4 小时日志备份在 `imex_dt2.0_tend28800_M0_WEAKFILT_restart.log.bak_killed_20261102_1512`。
- **顺带发现的真 bug**：`lrestart_amr` 只从 pvd 最后一条找 `iter_N.p4est`，但代码只在第一次 dump 写 p4est → **任何 t>5400 的重启都会失败**，必须手工拷贝。建议修：每次 dump 都写 p4est，或 restart 时回退到最近可用的 p4est。
- 15:39 生产作业被一个外部 wrapper（`~/gpuopt/w2arm_filt.sh`，与我用的 `w2arm.sh` 只差 `DBG_FILTER=${FILTER:-true}` 一行，物理相同）重新拉起；我提前放好的 `iter_53.p4est` 让它正常从 t=15600 恢复。截至 16:22 已推进到 t≈16960（2040 solves，28.0 次迭代），GPU0 72%。
- **后续教训**：在这台机器上清理进程必须按 PID 或 `DBG_TAG`（`grep -z` 读 `/proc/<pid>/environ`），**绝不能用 `pgrep -f Jexpresso`** —— 生产和 benchmark 的命令行一模一样。

---

## 9. S3（状态常驻）的关键发现（2026-11-03 02:00）

**Stage 1（RHS 上下文常驻）生产实测**：同 GPU0、12 rank、150 步 A/B，1.7777 → **1.7573 s/step（−1.1%）**，dump 位级相同。
比按字节数预估的 −6% 小得多，原因：

1. **H2D 是异步的**，会和前面排队的 kernel 重叠；去掉上传几乎不省时间。真正花时间的是**强制同步的 D2H**
   （rhs `front down` 17.7 ms + `asm down` 7.2、f_imp `walls+down` 17.7，合计 ~43 ms/次调用）。
2. **`front down` 不是纯搬运**：`copyto!(params.uaux, Q); uaux2u!(u, ...)` 把 Dirichlet 壁面 BC 写回了**状态 `u`**——
   直接跳过会改变物理。S3 必须先把这条 BC 做成 device kernel 作用在 `d_u` 上，而不是省掉这次拷贝。
   另外 11 个微物理场的 D2H 是给 host 诊断（gstat/qn_profile）用的，可以按需/延后。

**S3-v1 设计（按这两条修正后）**：
- `rhs_device.jl`：新增 `_gpu_rhs_bc_dev!`（BC 作用在 device 状态）、`_gpu_rhs_assemble_dev!`（写 device）、`rhs_dev!`；
- `schur_gpu.jl`：`_gpu_fimp_dev!`（device 进、device 出）；
- `ark.jl`：`d_fE/d_fI/d_k/d_tmp/d_U/d_u` 设备缓冲 + device 广播做 stage combine；每步只 D2H 一次 `u`（滤波/诊断用）；
- 求解器先保持 host 进出（每步 3 次 tmp D2H + 3 次 U H2D 的桥接，约 41 MB/步），下一步再上 device。
- 预计净收益：**−100…150 ms/步**（比原估的 −250 小，因为上传本来就重叠了）。

---

## 10. S3（状态常驻）实验结论：**否决**（2026-11-03 09:35）

实现完成并跑通了生产算例（`JEXPRESSO_STATE_DEV=1`，12 rank、150 步、两窗口）：

| 配置 | W1 | W2 | 均值 | Krylov 迭代 |
|---|---|---|---|---|
| host 状态（生产配置） | 1.6897 | 1.6679 | **1.6788** | 28.8 |
| device 状态（S3） | 2.0528 | 2.0474 | **2.0501（+22%）** | 29.7 |

显存都是 ~8.0 GB/卡（device 版多 96 MB/rank，被 pool 吸收）。

**为什么慢**：S3 省掉的是 rhs/f_imp 的 D2H，但 Schur 求解仍在 host，于是每步多出 **6 次桥接**
（3× tmp D2H + 3× U H2D）加滤波往返 2 次、FSAL 镜像 1 次。每次 `copyto!(host, CuArray)` 都会
**排空 GPU 流水线**，实测每步多 ~0.37 s，比省下的 ~0.2 s 还多。

**结论**：在"求解器还在 host"的前提下，状态常驻不划算。要让它变正，必须把 Schur 的
B 构建 / setup_rhs / recover 也搬到 device（再 ~200 行），但即使那样，按今天的同步开销估计
上限也只有 1.55-1.60（+5-8%），风险远大于收益。
**生产配置维持 host 状态路径（1.679 s/step）**；S3 代码保留在 `JEXPRESSO_STATE_DEV=1` 开关后面。

### 期间修掉的三个真 bug（对以后有意义）

1. `@.` 会把 `view` 也点乘 → `broadcast(view, u, range)`，尺寸炸；必须写 `Vd[q] .= view(...) .- view(...)`。
2. `_gpu_rhs_inviscid_checked!` 无条件 `u2uaux!`（host 循环索引 device 数组）→ device 模式要跳过。
3. `vec(permutedims(qe))` 是**点优先**布局（一个点的 8 个变量连续），不是场优先；
   `qe` 的扁平上传要用 `vec(qe)`（列优先 = 一场接一场）。这一条把 f_imp 结果放大了 ~1e6 倍，
   并让 GMRES 因 bnorm=NaN 直接"0 次迭代收敛"。

---

## 11. 全设备化（everything on GPU）：**修正——改用 CUDA 池大小后成立**（2026-11-04 00:45）

> 修正说明：下面 §11 原结论"否决"是在 `JULIA_CUDA_SOFT_MEMORY_LIMIT=0.35GiB` 下得到的，**该结论已被推翻**。
> 真正的变量是 CUDA 分配器的 soft limit：设备态 + 设备滤波让每卡缓冲从 8 GB 涨到 16 GB，
> 0.35 GiB 的池子太小，分配器退回 `cudaMalloc/free`，每个 rank 被拖慢，集合通信等待随之被放大
> （`dss mpi wait` 2.08 → 7.79 ms），看起来像"MPI 被拖慢"。把池子放到 4 GiB，同一份代码：

| 配置（同树、同会话、背靠背、12 rank、单卡空闲、各 60/150 步） | s/step | 显存/卡 | util | 求解/次 |
|---|---|---|---|---|
| host 路径（生产配置） | 1.6935 | 8.0 GB | 74% | 0.285 |
| 全设备，CUDA 池 0.35 GiB | 2.7825 | — | — | 0.669 |
| **全设备，CUDA 池 4 GiB** | **1.3125 / 1.3158** | **15.9 GB** | **93%** | **0.208** |

- 速度 **−22.5%**（1.694 → 1.312 s/step），代价是显存 8.0 → 15.9 GB/卡、util 74% → 93%；
- 池大小不改变数值：FULL_L1（0.35 GiB）与 FULL_F1（4 GiB）的 `iter_46` **md5 完全一致**（`d9c88daa…`）；
- 与 host 参考（`182e777e…`）的差异是 ulp 级差异在 150 步湍流里的混沌放大，装置层面已分别核对到 1e-16（求解）/ 1-2 ULP（滤波）。

### 旧结论（0.35 GiB 池下，已被推翻）


三腿 A/B：同树、同会话、背靠背、12 rank、GPU0 空闲、各 30 步，**唯一差别是开关**，无任何 sync 插桩：

| leg | STATE_DEV | 求解 | matvec | orth | dss mpi wait | column solve | 整步 |
|---|---|---|---|---|---|---|---|
| ABS | 0 | host（未改） | 5.07 ms | 0.99 | 2.08 ms | **0.2823 s** | **1.683 s/step** |
| ABH | 1 | host（未改，桥接） | 7.93 | 2.79 | 5.06 | 0.4524 | 2.078 |
| ABD | 1 | **device（新）** | 8.34 | 3.33 | 7.79 | 0.4578 | 2.213 |

- ABS 复现了 03:19 的基线（0.2823 vs 0.274/0.2847）→ **机器和树都没问题，基线今天可复现**；
- 只翻 `STATE_DEV` 0→1（求解代码完全不动）就 +0.17 s/次（+60%）；**设备求解在同样条件下与 host 求解持平（0.4578 vs 0.4524）**，即"设备求解更慢"是伪结论；
- 所有 GPU 子核时间三条腿一致（spmv 1.13/1.15、elem 0.25/0.23、pointwise 0.48/0.46、x pack 1.21/1.14、x sum+minv 1.65/1.72），**只有 MPI 集体操作变慢**：`dss mpi wait` 2.08 → 5.06 → 7.79 ms，orth 里的 fused reduction 0.99 → 2.79 → 3.33 ms；
- 机制：MPS 下 12 个 rank 共享一块 GPU，设备态路径让每步 GPU 工作量更大且更不均匀，各 rank 到达 halo/Allreduce 的时间差被拉大，每次集体操作都要等最慢的 rank。**host 态的 host 计算段反而起到了"负载均衡"作用**；
- 每解的 host 流量三条腿完全相同（30–31 fused!、3 wdot、33–34 D2H）→ 设备路径没有多出来的逐列归约或往返。

**结论**：在本机（2×3090 + MPS，12 rank 挤一块卡）上，"把所有东西搬上 GPU"是净亏：1.683 → 2.078（仅状态常驻）→ 2.213（再加设备求解）。**生产配置保持 host 态路径（1.679 s/step，−41%）**；全设备代码保留在 `JEXPRESSO_STATE_DEV/SCHUR_DEV_SOLVE/FILTER_GPU` 三个开关后面，作为实验记录。

要翻盘只有两条路，都不是"搬代码"能解决的：
1. 减少每次 matvec 的交换轮数（NCX 单轮）或让 halo 交换与 GPU 计算重叠；
2. 部署层面减少每卡 rank 数（3×6 / 2×8 并发，实测聚合吞吐 +40–55%）。
