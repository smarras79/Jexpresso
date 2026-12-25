# GIGALES IMEX 一步之内：CPU / GPU 分工图

![CPU/GPU 分工](cpu_gpu_mindmap.png)

> 12 rank、Δt=2 s、1×RTX3090。数字来自生产算例（每 rank 123,753 点 / 1,736 单元）的实测相位分解。

## 一、CPU / Host 侧

### 每步都跑（host 配置下）
| 内容 | 代价 | 说明 |
|---|---|---|
| **滤波** | **63 ms/步** | 张量积滤波（每单元 3 方向 × 5³）+ DSS + `u2uaux!`/`uaux2u!`；其中 AMR 的 `DSS_nc_gather/scatter` ≈37 ms（host + MPI） |
| **Schur 求解的 host 段** | **≈62 ms/次（3 次/步）** | B 构建、`setup_rhs` 的 host 循环、`recover`、dst 回写；占一次求解（285 ms）的 22% |
| **rhs 的 host 段**（5 次/步） | 合计 ≈0.2 s/步 | `u2uaux!`、`reset*`、front 末尾 `uaux2u!` + 11 个微物理场 D2H、assemble 的 7 场 D2H、`RHStoDU!` |
| **f_imp 的 host 段**（4 次/步） | 合计 ≈50 ms/步 | `V = u − qe` 循环、`du` 的 D2H + scatter |
| **ARK stage 组合** | 26 ms/步 | 6 次 7×npoin 的 axpy（`tmp`/`u`） |

### 低频率 / 一次性
- **诊断与输出**：gstat、qn_profile、LES 统计、water budget、VTU dump、心跳、crash guard、CFL 监控（每 30 s–5 min 仿真时间）
- **MPI 中转**：MPI 不是 CUDA-aware（`MPI.has_cuda() == false`），所有 halo/NCC 交换都要经 host 打包中转（DSS halo 1.14 MB/rank）
- **时间循环**：SciML 积分器、回调、步长控制
- **一次性（setup）**：读网格、分区、preadapt/AMR、算子与预条件构建、系数缓存

## 二、GPU 侧（CUDA）

| 内容 | 说明 |
|---|---|
| **rhs 物理内核**（5 次/步） | front（微物理 + Dirichlet BC）、inviscid、viscous/SGS、MOST 面通量、DSS 元素组装 |
| **f_imp**（4 次/步） | Schur 约化的 19 个核：`project_n`、`assemble_n`、主 kernel |
| **Schur 求解**（3 次/步） | GMRES 的 matvec / orth、B 构建（device 版）、recover、dst |
| **滤波（device 版）** | 张量积（1 block/单元）、点-CSR 组装、DSS halo、NCC gather/scatter、mass divide |
| **stage 组合（device 版）** | `@.` 广播做 `tmp`/`u` 的 axpy |
| **常驻 device 数据** | mesh/conn/Je/ω/Minv、算子系数、状态（fE/fI/u/uprev/tmp/k/fsalfirst） |

## 三、PCIe 上的搬运（D2H/H2D）

- host 配置：每步约 **15–20 次**状态级搬运（rhs 5 次 × 8 MB 上传 + 7 场下载、f_imp 4 次 × 7 MB、滤波 2 次 × 6.9 MB、求解 6 次桥接）；
- 全设备配置：每步只剩 **1 次 D2H**（`u` → host 镜像，给诊断/输出），MPI 载荷仍走 host（小）。

## 四、三个配置的实测（同树、同会话、背靠背、12 rank、单卡空闲）

| 配置 | s/step | 备注 |
|---|---|---|
| 基线（W2 budget 开） | 2.828 | 起点 |
| **host 路径（生产）** | **1.679** | W2 关 + 系数缓存 + Stage 1，位级不变 |
| 全设备（CUDA 池 0.35 GiB） | 2.783 | **分配器抖动**：池太小，大缓冲退回 `cudaMalloc`，每个 rank 被拖慢 → 集合通信等待放大 |
| **全设备（CUDA 池 4 GiB）** | **1.311（−22%）** | 同一份代码，只改 `JULIA_CUDA_SOFT_MEMORY_LIMIT` |

**教训**：`JULIA_CUDA_SOFT_MEMORY_LIMIT` 在设备态配置下不是"省显存的免费优化"，设太小会把性能打回原形；池大小要按"设备缓冲总量 + 余量"来定。
