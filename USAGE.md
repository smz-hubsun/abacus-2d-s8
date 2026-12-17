# 从自己的结构运行
公开版不附原子数据。请先准备三件套并替换模板路径。

在工作目录放置 ABACUS 的 INPUT、STRU、KPT。用 examples 中一个目录作模板，若单独复制结构目录，记得把 INPUT 的 pseudo_dir 和 orbital_dir 改到实际数据目录。程序不读取旧算例的电荷、哈密顿量或 HSE 参考。命令行入口是随包提供的 abacus-2d，下面三个值由启动器识别，不能直接交给官方 abacus。

| INPUT 的选择 | 在工作目录运行 | 实际计算 |
|---|---|---|
| dft_functional LMBJ_SPATIAL | abacus-2d | PBE 初始化 → 空间加权 LmBJ 自洽 |
| dft_functional SCHEME_B | abacus-2d | PBE 初始化 → 弱张量和 GLLB-SC 分别自洽 → C 装配与重新对角化 |
| dft_functional LMBJ_WEAK | abacus-2d | PBE 初始化 → 弱张量自洽 |

可以保留模板里的 PBE 或 LMBJ 并使用命令行显式选择。命令行优先。三个命令独立运行，不覆盖原始输入。

```bash
THREADS=6 abacus-2d spatial
THREADS=6 abacus-2d B
THREADS=6 abacus-2d all --out compare
```

默认启用固定 AO 缓存。用 --no-cache 关闭。不要套 mpirun。每次运行创建独立目录 OUT.2D-方法 或 --out 指定的新目录，子目录保存实际使用的 INPUT、STRU、KPT 与 stdout.log。程序用 Python 调度和检查，ABACUS C++ 执行自洽，scheme_b.c 实现 B 矩阵装配和重新对角化。空间加权的轨道响应按局域 3c(r)−2 加权并参与下一轮迭代。B 的最终有效矩阵不反馈密度，所用占据子空间由 GLLB-SC 决定。

## 新体系必须调整的输入

1. STRU 中 ATOMIC_SPECIES 紧接 NUMERICAL_ORBITAL，各元素须有匹配的标量 NC 赝势、同名追加 .tb09 的增广数据和 .orb 轨道。确保三者元素、价电子组态与生成版本一致。普通 UPF 单独使用不够。示例质量字段用于固定结构占位，换材料时填真实信息。相对目录从启动位置解释。仅支持标准文件名和无空格路径。
2. 固定晶胞、非磁、无 SOC、中性、闭壳层、有正带隙。单 MPI，LCAO，lapack，symmetry -1，gamma_only 0，fit，scf_thr 不大于 1e-7，nbands 要有空带。用例中的 100 Ry、基组、胞高、混合比例和网格需自行做收敛测试。程序由运行日志获得电子数和各角动量的径向函数数目，核对占据、总轨道数与 H/S 谱。原文件中的 suffix、输出项、初始化由启动器管理。禁止重启、显式改电荷或改变文件名。
3. KPT 为无偏移 Gamma 自动网格 Nx Ny 1 0 0 0，Nx、Ny 为 1 至 99。第三方向为真空，方案 B 要求实空间块 Rz=0，不能用于跨真空耦合。可选 KPT_BAND 使用 Line 分数坐标，各行给坐标、到下一点的分段数、可选单词标签，末行分段数为 1。非六方结构请换成自身路径，不设路径时只输出自洽网格谱。B 的价带顶对齐仅用自洽网格，路径不参与构造。
4. B 限 510 个原子以内、总 AO 少于 4096。矩阵内存随轨道数平方增长，默认 --fft 24 --radius 26 分别控制面内实空间反变换采样和 Å 截断。仅 FFT 缓冲区就需要 16 × FFT² × AO² 字节。先用小体系测试，检查回读误差并分别收敛两项。大体系可能在达到上限前耗尽内存。
5. 不支持金属、部分占据、磁性缺陷、力、应力或弛豫。通过程序验证仅代表数值流程一致，不能证明对新材料的实验精度。

## 输出

- meta.json 记录元素基组、总 AO、占据带数、k 网格和各阶段秒数。results.json 的 gap_eV 对应所选路径或网格，native_gap_eV 为各自洽原生网格带隙。两者都不保证捕获整个布里渊区的极值。
- spatial、weak、GSC、PBE 下的 OUT.test 含 ABACUS 原始输出。B/OUT.ABACUS 含最终 H/S，B/direct.dat 末尾有五个诊断点。B/bands.csv 已剔除它们。B/reload_target.dat 是实空间回读检查。查看 reload_edge_max_eV，过大时调整 --fft 和 --radius。GSC 的 KS 带隙与 B 不同。
- 各分支 bands.csv 为分数坐标与未平移的 eV 本征值。提供路径时输出 bands.png，各图以本方法路径价带顶为零。检查失败时先看相应子目录 stdout.log、OUT.test/warning.log。不要把未输出 PASS 的计算当作已验证结果。
