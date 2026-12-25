import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib import font_manager as fm

fp = "/Library/Fonts/Arial Unicode.ttf"
fm.fontManager.addfont(fp)
zh = fm.FontProperties(fname=fp).get_name()
plt.rcParams["font.family"] = zh

fig, ax = plt.subplots(figsize=(22, 13), dpi=130)
ax.set_xlim(-15.8, 15.8); ax.set_ylim(-8.9, 6.7); ax.axis("off")

C_CPU, C_GPU, C_MID, C_MEAS = "#dbe9f6", "#dff0dd", "#eeeeee", "#fff6d6"
E_CPU, E_GPU = "#4a7fb5", "#4f8f4f"

def box(x, y, w, h, text, fc, ec, fs=10.5, weight="normal", ha="left", pad=0.18):
    ax.add_patch(FancyBboxPatch((x, y - h/2), w, h, boxstyle="round,pad=0.10,rounding_size=0.12",
                                fc=fc, ec=ec, lw=1.4))
    ax.text(x + (pad if ha == "left" else w/2), y, text, va="center", ha=ha,
            fontsize=fs, fontweight=weight, linespacing=1.35)

def link(x1, y1, x2, y2, color, ls="-", lw=1.6):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="-", color=color, lw=lw, ls=ls,
                                connectionstyle="arc3,rad=0.0"))

# center
box(-2.6, 0.15, 5.2, 1.25,
    "GIGALES IMEX 一个时间步\nΔt = 2 s · 12 rank · 1×RTX3090",
    C_MID, "#666666", fs=13, weight="bold", ha="center")

# ---------------- CPU ----------------
cx, cw = -15.0, 6.0
box(cx, 4.2, cw, 0.9, "CPU / Host", C_CPU, E_CPU, fs=15, weight="bold", ha="center")
link(-2.6, 0.4, cx + cw, 4.2, E_CPU, lw=2.2)

cpu_items = [
 (3.0, "滤波（host 配置）  63 ms/步\n张量积 + DSS + u2uaux/uaux2u\n其中 AMR 的 DSS_nc gather/scatter ≈37 ms"),
 (1.5, "Schur 求解的 host 段  ≈62 ms/次\nB 构建 · setup_rhs 循环 · recover · dst 回写\n（求解总 285 ms/次，占 22%）"),
 (0.1, "rhs 的 host 段（5 次/步）\nu2uaux! · reset · front 的 uaux2u\n+11 个微物理场 D2H · assemble 7 场 D2H · RHStoDU!"),
 (-1.3, "f_imp 的 host 段（4 次/步）\nV = u − qe 循环 · du 的 D2H + scatter"),
 (-2.5, "ARK stage 组合  ≈26 ms/步\n6 次 7×npoin 的 axpy（host 配置）"),
 (-3.7, "MPI 中转（MPI 非 CUDA-aware）\nhalo 打包 D2H → MPI → H2D（1.14 MB/rank）"),
 (-4.9, "低频：诊断/输出（gstat、qn_profile、\nLES 统计、VTU dump、心跳、CFL）\n+ SciML 时间循环与回调"),
 (-6.1, "一次性：读网格 · 分区 · preadapt/AMR ·\n算子与预条件构建 · 系数缓存"),
]
spine_x = cx - 0.45
ax.plot([cx - 0.2, spine_x, spine_x], [4.2 - 0.45, 4.2 - 0.45, cpu_items[-1][0]], color=E_CPU, lw=1.4)
for y, t in cpu_items:
    h = 0.95 if t.count("\n") >= 1 else 0.62
    ax.plot([spine_x, cx], [y, y], color=E_CPU, lw=1.0)
    box(cx, y, cw, h, t, C_CPU, E_CPU, fs=8.6)

# ---------------- GPU ----------------
gx, gw = 9.0, 6.0
box(gx, 4.2, gw, 0.9, "GPU（CUDA）", C_GPU, E_GPU, fs=15, weight="bold", ha="center")
link(2.6, 0.4, gx, 4.2, E_GPU, lw=2.2)

gpu_items = [
 (2.95, "rhs 物理内核（5 次/步）\nfront（微物理+BC）· inviscid · viscous/SGS\n· MOST 面通量 · DSS 元素组装"),
 (1.75, "f_imp（4 次/步）\nSchur 约化 19 个核：project · assemble · kernel"),
 (0.55, "Schur 求解（3 次/步）\nGMRES 的 matvec / orth · B 构建 · recover · dst"),
 (-0.65, "滤波（device 版）\n张量积 1 block/单元 · 点-CSR 组装\n· DSS halo · NCC · mass divide"),
 (-1.85, "stage 组合（device 版）\n@. 广播：tmp/u 的 axpy"),
 (-3.05, "常驻 device 数据\nmesh/conn/Je/ω/Minv · 算子系数 · 状态 fE/fI"),
 (-4.25, "每步唯一一次 D2H\nu → host 镜像（给诊断/输出）"),
]
spine_x = gx + gw + 0.45
ax.plot([gx + gw + 0.2, spine_x, spine_x], [4.2 - 0.45, 4.2 - 0.45, gpu_items[-1][0]], color=E_GPU, lw=1.4)
for y, t in gpu_items:
    h = 0.95 if t.count("\n") >= 1 else 0.62
    ax.plot([spine_x, gx + gw], [y, y], color=E_GPU, lw=1.0)
    box(gx, y, gw, h, t, C_GPU, E_GPU, fs=8.6)

# ---------------- measurements ----------------
box(-15.0, -8.05, 30.0, 1.05,
    "实测（同树、同会话、背靠背、12 rank、GPU0 空闲）\n"
    "host 路径  1.6935 s/步（生产配置，W2 关 + 系数缓存 + Stage 1）    |    "
    "全设备（0.35 GiB CUDA 池）  2.7825 s/步  ← 分配器抖动    |    "
    "全设备（4 GiB CUDA 池）  1.3114 s/步（−22%）",
    C_MEAS, "#b08a00", fs=10.5, ha="center")

ax.text(0, 6.1, "GIGALES 一步之内：哪些在 CPU、哪些在 GPU", ha="center", fontsize=19, fontweight="bold")
ax.text(0, -6.95, "蓝 = CPU / Host　　绿 = GPU（CUDA）　　黄 = 实测（12 rank，单卡）", ha="center", fontsize=10, color="#555555")
plt.tight_layout()
out = "maps/cpu_gpu_mindmap.png"
plt.savefig(out, bbox_inches="tight", facecolor="white")
print("saved", out)
