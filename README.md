# ABACUS 2D S8 · 二维材料能带计算
 
**非官方研究版** · smz-hubsun 于 2026-12-17 发布的修改版，未经 ABACUS 官方认证或背书。[改动与许可](NOTICE.md)

基于 [ABACUS](https://github.com/deepmodeling/abacus-develop) 的独立研究版。支持空间加权 LmBJ、弱张量 LmBJ 和方案 B。适用于固定结构、非磁性、无 SOC 的二维半导体和绝缘体。未纳入官方发行版。

**[下载运行包](https://github.com/smz-hubsun/abacus-2d-s8/releases/download/s8-pp/ABACUS-2D-S8-PP.tar.xz)** · [安装](INSTALL.md) · [计算说明](USAGE.md) · [CASTEP 原子数据生成](pp/CASTEP.md) · [全部下载与校验文件](https://github.com/smz-hubsun/abacus-2d-s8/releases/tag/s8-pp)

## 开始前请准备原子数据

公开版提供 MoS₂、WSe₂、h-BN 的 INPUT、STRU、KPT 和路径模板。**不含任何示例赝势、.tb09 或 .orb 文件，也不含 CASTEP 主程序。** 每个元素需要一对匹配的 X.upf 和 X.upf.tb09，以及独立的数值原子轨道。仅有普通 UPF 无法运行两套主方案。已有配对文件时无需安装 CASTEP。

1. 在 Ubuntu 22.04 x86_64 或对应 WSL2 中按 [安装说明](INSTALL.md) 安装 Release 运行包。GitHub 的 Code → Download ZIP 只有代码。
2. 复制 examples 中的模板到工作目录。换结构时同步修改 STRU、INPUT 的 pseudo_dir 和 orbital_dir、KPT，按倒格矢重写 KPT_BAND。
3. 在工作目录中运行以下命令之一。启动器负责生成各阶段输入，单 MPI 进程运行。不要把自定义的泛函名直接交给官方 abacus。

```bash
abacus-2d spatial
abacus-2d B
abacus-2d all
```

| 选项 | 计算流程 |
|---|---|
| spatial | PBE 初始化，空间加权 LmBJ 响应参与自洽 |
| weak | PBE 初始化，弱张量 LmBJ 自洽 |
| B | PBE 初始化，分别完成弱张量与 GLLB-SC 自洽，再由 C 程序组装并对角化有效哈密顿量。最后的矩阵不反馈密度 |

结果在 OUT.2D-方法 下。先检查 PASS、results.json、meta.json，再看分支目录的 bands.csv 和 bands.png。方案 B 还输出实空间 H/S 矩阵。计算前请核对 [适用条件和内存需求](USAGE.md)。

## 如何评价结果

[九种原子数据的检查记录](pp/validation.csv) 和 [h-BN 重生成前后对照](pp/hBN.csv) 仅用于复现性评估。N、O、Mo、S 的辅助赝原子自检存在已知失败，详见 [辅助数据说明](pp/CASTEP.md)。h-BN 的带隙有明显偏差。使用新材料、缺陷或大胞前请独立验证能带和收敛性。

## 源码与许可

[源码编译说明](BUILD.md) · [ABACUS 许可](src/LICENSE) · [Libxc 许可](lib/LICENSE-Libxc)。请从 Release 获取包含 Libxc 源码的完整构建包。仓库中的 src 为本研究版使用的 ABACUS 源码，已省略测试数据。请在研究中注明所用版本、计算方法与原子数据来源。

