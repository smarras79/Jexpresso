# JACC 化（T1–T3）：状态、验证与剩余工作

分支（supertang 无 git，用树副本代替）：`~/gigales_imex_gpu_jacc`（从 `~/gigales_imex_gpu` 复制）
补丁：`jacc_t2_t3.patch`（472 行 diff，128 行新增；只动
`src/kernel/solvers/hevi/schur_gpu.jl` 和 `schur_gpu_ncx.jl`）
备份：`schur_gpu.jl.bak_pre_jacc`、`schur_gpu_ncx.jl.bak_pre_jacc`

## 一、做了什么

| 轮次 | 内容 | 结果 |
|---|---|---|
| T1 | `_katomic_add!`、`_kgrad!`、`_kdiv!`、`_kperm!` → `JACC.parallel_for`（扁平索引，去掉 5×5×5 线程块 + shared tile） | 跑通 |
| T2 | `_kfimp!`（f_imp 的 7 输出单元核）→ JACC 扁平核；NCX 的 `_kncx_pack!/_sum!/_hang!/_hwrite!` → JACC（元组参数拆成 3 个数组，因为 JACC 只转换顶层数组参数） | 跑通 |
| T3 | cuSPARSE `mul!(y, Bin/Bout, x)` → JACC CSR 核 `_spmv!`（用 `A.rowPtr/colVal/nzVal`），8 处调用点 | 跑通 |

结果：**两个文件里 `@cuda` 归零**（原 10 处）。`CuArray`/`CUSPARSE`/`CUDA.` 还剩（见第四节）。

## 二、两个基准（同一张 3090，真实规模）

| 内核 | 改前（CUDA） | 改后（JACC） | 说明 |
|---|---|---|---|
| 单元梯度 `_kgrad!`（217k 节点） | 0.353 ms | **0.105 ms（3.4× 快）** | 5×5×5=125 线程/块占用率太低；扁平 256 线程/块反而更好，**结果位级相同** |
| SpMV（123,753 行 / 217k nnz） | 0.046 ms（cuSPARSE） | 0.051 ms（1.11× 慢） | 差 9e-16 |

## 三、验证（8 rank、小网格、GPU1、MPS）

`10x2x30` 冷启动 60 步（t=0→120 s），核 28–31 + 51–54，`DBG_TAG=JACC3` vs 参考 `REF8`（未改的主树）：

```
JACC3: SMOKE_EXIT_SUCCESS 00:32:01，185 solves，12.0 Krylov/解
REF8 : SMOKE_EXIT_SUCCESS 00:43:38，同
iter_2 / iter_3 / iter_4 / iter_5 的 VTU md5  →  全部 SAME
```

即：**T1–T3 的 JACC 版本与 CUDA 版本逐位相同**（同 rank 数、同分区）。

性能（小算例，和 ALIGN_mu003 共用 GPU1，噪声大）：

| | REF8 | JACC3 |
|---|---|---|
| measured step | 0.434 s | 0.426 s |
| matvec | 2.56–2.59 ms | 2.76–2.82 ms（+7%） |
| solve | 0.083 s | 0.083 s |

小算例上 matvec 慢 7%（SpMV/NCX 的启动开销占比大），整步在噪声内；**生产规模（123k 点/rank）还没测**——基准显示单元核在那边是净赚，但它在 matvec 里只占 ~0.25 ms/5.2 ms，整体预计 ±3%。

## 四、T4：GMRES 的 BLAS —— 实测结论（F64，真实形状）

JACC 的三条路线 vs cuBLAS（123,753 维、j=10、Float64，这正是 GMRES 里的真实调用）：

| GMRES 里的调用 | cuBLAS | JACC 等价物 | 倍数 |
|---|---|---|---|
| `Gd[1:j] = V[:,1:j]' * p`（DCGS2 融合归约，每迭代 1 次） | 0.150 ms | j 次 `parallel_reduce`：0.932 ms | **6.2× 慢** |
| `dot(p,p)`（`_gpu_wdot`，每迭代 ~3 次） | 0.692 ms | 1 次 `parallel_reduce`：2.83 ms | **4.1× 慢** |
| `p -= V[:,1:j] * a`（每迭代 2 次） | 0.180 ms | `parallel_for` 行并行：0.523 ms | **2.9× 慢** |
| 同上，但 V 按 **(j × npoin) 转置存放**（k 连续） | 0.180 ms | 0.151 ms | **0.83×（快 17%）** |

两个原因：
1. **布局**：现在 `V` 是 (npoin × j) 列主序，线程读 `V[i,1..j]` 要跨 123k×8 B 跳 10 次；改成 (j × npoin) 后同样 10 个值连续，`gemv` 就反超 cuBLAS。
2. **归约的固定开销**：`parallel_reduce` 每次要一次 kernel + 一次 D2H，~85–90 µs，跟数据量关系不大；cuBLAS 的 gemv/dot 一次调用就完成 j 个点积。

### 结论

- **`p -= V*a` / `W -= V*c` 这两处可以搬**：把基向量同时按 (j × npoin) 维护一份（每加一列多写 1 MB，20 列/解，可忽略），JACC 版本 **0.83× cuBLAS（更快）**。
- **DCGS2 的融合归约和 `dot` 不建议搬**：就算换了布局，j 次独立 reduce 仍是 ~6×，每次迭代多 ~0.8 ms → 每步多 **~60 ms（+3.5%）**。

所以 T4 的现实选项是：
- **A（推荐）**：搬两处 gemv + 基向量转置存放；融合归约和 dot 保留 cuBLAS，注释里写明"实测 6.2×/4.1×"。源码里只剩 3 处 cuBLAS 调用。
- **B（纯 JACC）**：全搬，代价 +3.5% 步时（1.73 → 1.79 s/step）。
- **C（不搬）**：T4 保持现状。

## 五、还剩什么（要到"源码里没有 CUDA"）

| 块 | 现状 | 计划 |
|---|---|---|
| GMRES 的 BLAS | 15 处 `mul!`（cuBLAS gemv/gemm：`V'·PW`、`V·c` 更新） | T4：`parallel_reduce` 逐列做点积 + `parallel_for` 做 axpy；**可能比 cuBLAS 慢**，要先做 spike |
| 分配/拷贝层 | 40 处 `CuArray`、6 处 `CUSPARSE` 类型、58 处 `CUDA.`（`zeros`/`synchronize`/`Array()`） | T5：`_dev(x)=JACC.array(jb,x)`、`_host(x)=Array(x)`、`_zeros`、`JACC.synchronize`；CSR 容器自己建 rowPtr/colVal/nzVal |
| SpSV 预条件 | NOPC 下是死代码 | 不搬；真要开预条件再写 JACC 版 Jacobi/ILU0 |

## 六、状态常驻 Stage 1：RHS 上下文常驻（2026-11-03 01:0x）

`rhs_device.jl` 里 `_RHS_CTX` 原来是**每次 rhs! 调用开头释放**的，于是每个 pass 都重新上传
`uaux`(8 MB) + `qe`(7 MB) + `z`(1 MB)，一次 rhs! 传两遍。改成：

- `_rhs_ctx!` 首次建立后**常驻**；每次调用只 `copyto!(Q, uaux)` 一次（`_RHS_CTX_FRESH` 标志）。
- `_gpu_rhs_front!` 复用 ctx 的 Q/qe/z，不再 `_jarr` 三份。
- front 末尾把 ctx 换成微物理输出时，**释放上一次调用的 11 个 M 数组**（否则每步漏 11 MB）。
- `_rhs_gpu_begin!` 只清残留的 E，不再释放 ctx；网格变了（AMR）才重建。

**验证**：8 rank、小网格、60 步，`iter_2..iter_5` 的 VTU 与未改的 REF8 **md5 全 SAME**。

**预期收益**（按 R4 的相位预算，生产算例 123k 点/rank）：一次 rhs! 少传 ~16 MB（qe+z 每次、uaux 少一遍），
5 次/步 ≈ **−80 MB/步 ≈ −110 ms/步（−6%）**。小算例（17.6k 点）只有 1/7 的量，淹没在噪声里，
实测要等一个空窗口在生产 dump 上跑（`bench_patch2` + 这三个补丁）。

**代价**：ctx 常驻 `qe+z+Tabs+qn` ≈ 10 MB/rank（12 rank 合计 +0.12 GB）。

**生产算例实测（GPU0、12 rank、150 步、同 GPU 同环境 A/B）**：

| | W1 | W2 | 均值 |
|---|---|---|---|
| REF0（无 Stage 1） | 1.8062 | 1.7492 | 1.7777 |
| S3M（Stage 1） | 1.7753 | 1.7393 | **1.7573（−1.1%）** |

**比按字节数预估的 −6% 小得多**，原因值得记下来：H2D 拷贝默认**异步**，会和前面的 kernel 重叠，
去掉它几乎不省时间；真正卡时间的是**强制同步的 D2H**。所以 S3 的重点应该放在
"把 D2H 拿掉"（front down 18 ms + f_imp walls+down 17.7 + asm down 7 ≈ 43 ms/次调用），
而不是"少上传几 MB"。

## 七、S2（f_imp 常驻）与 S3 的实施计划

### S2（已实现，待 JACC5 验证）：f_imp 的 device 状态常驻

- `Vd`（nimp 个 npoin 向量）和 `E`（nimp 个单元数组）不再每次调用分配/释放，挂在 `_FIMP_STATE`；
- `u` 一次性上传（7 场连续 6.9 MB），`V = u - qe` 由 JACC 核 `_kfimp_state!` 在 device 上算（原来是 host 循环 + 每场一个 `CuArray`）；
- `qe` 也常驻（每次网格重建才上传）。
- 省：host 循环（~1-2 ms/次）+ 5 次小分配；**每次调用 4 次 → ~10 ms/步**。
- 代价：`Vd+E+qe` ≈ 6 MB/rank。

### S3（状态常驻主菜，未做）：ARK 状态整体上卡

要改 4 个文件、约 400-500 行，收益最大（~250-300 ms/步，14-17%）：

| 文件 | 改动 |
|---|---|
| `ark.jl` / `HEVI_ARK_Cache` | 加 device 镜像 `fEd[1..4], fId[1..4], Ud, uprevd, tmpd, kd, fsalfirstd`（7×npoin ≈ 6.9 MB 一个，约 10 个 → **+69 MB/rank**）；host 数组保留给滤波/诊断/输出 |
| `ark.jl` 步内 | 每步只上传一次 `uprev`；stage combine 改为 JACC 核（`tmpd = uprevd + Σ dt·a·f`）；`u` 每步只 D2H **一次**（滤波用），滤波后 H2D 回去再算 FSAL |
| `rhs_device.jl` | 新增 `_build_rhs_dev!(RHSd, ud, ...)`：跳过 host 的 `u2uaux!`/`resetbdyfluxToZero!`，汇编结果写 device（现在 `_gpu_rhs_assemble!` 写 host Matrix，7 场 D2H） |
| `schur_stage.jl` | `imex3d_solve_schur!` 的 B 构建 / dst 回写搬到 device（现在是 7×npoin 的 host 循环） |
| `filter.jl` | 先保留 host 版（每步 D2H+H2D 约 5 ms）；之后再上 JACC/KA 核 |

省下的搬运（按 R4 相位预算）：rhs 5 次 × (front down 18 + asm down 7) ≈ 125 ms/步；f_imp 4 次 × walls+down 11 ≈ 44 ms/步；加上 stage 里不再逐次同步 ≈ **−250…300 ms/步**。

风险：`u`/`fI`/`RHS` 的类型从 `Vector` 变 device 后，`ark.jl` 里所有 host 广播、`RHStoDU!`、SciML 接口、诊断（CFL/heartbeat/qn_profile）都要跟着改；建议单独开一个树做，保留现在这个绿的 branch。

## 八、复现

```bash
# 参考（未改）
bash ~/gigales_imex_runs/smoke_jacc.sh ~/gigales_imex_gpu      REF8  "28 29 30 31 51 52 53 54" 120
# JACC 分支
bash ~/gigales_imex_runs/smoke_jacc.sh ~/gigales_imex_gpu_jacc JACC3 "28 29 30 31 51 52 53 54" 120
# 对比
md5sum .../JACC3/.../iter_4/iter_4_01.vtu .../REF8/.../iter_4/iter_4_01.vtu
```

基准脚本：`~/gigales_imex_gpu_jacc/tools/jacc_spike.jl`、`jacc_spmv_spike.jl`
日志：`~/gigales_imex_runs/logs/smoke_JACC{2,3}.log`、`smoke_REF8.log`
