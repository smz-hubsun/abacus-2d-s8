# ABACUS 2D S8 安装

运行包用于 Ubuntu 22.04 x86_64 或同版本 WSL2。选择 Linux 本地磁盘和不带空格的目录。无需集群账号。先安装系统依赖。

```bash
sudo apt update
sudo apt install -y xz-utils openmpi-bin libopenmpi3 libelpa17 libscalapack-openmpi2.1 \
 libfftw3-double3 libopenblas0-openmp libgfortran5 libgomp1 python3 python3-numpy python3-scipy python3-matplotlib
tar xf ABACUS-2D-S8-PP.tar.xz
cd ABACUS-2D-S8
bash install.sh
export PATH="$HOME/.local/opt/abacus-2d-s8/bin:$PATH"
python3 "$HOME/.local/opt/abacus-2d-s8/pp/pp.py" list
```

新开终端后重新 export PATH 或用绝对路径。若安装到别处，运行 bash install.sh "/绝对路径/新目录" 并相应修改 PATH。安装脚本拒绝覆盖已有目录。运行包内置共享 Libxc，未附源代码树。源码在同目录的 ABACUS-2D-S8-source.tar.xz 中，包含对应的 ABACUS、方案 B、Libxc 源码以及编译说明。实际运行无需下载源码包。内部转交时请保留许可文件，并让接收人能够同时获取对应源码。公开包不附赝势、.tb09 或 .orb。

## 第一次运行
请先阅读 [原子数据准备](pp/CASTEP.md)。以 MoS₂ 为例，先把匹配的 Mo.upf、Mo.upf.tb09、S.upf、S.upf.tb09 和 STRU 列出的两个轨道文件放到 $HOME/my-data。下面命令假设目录名无空格。

```bash
cp -r "$HOME/.local/opt/abacus-2d-s8/examples/MoS2" "$HOME/my-MoS2"
cd "$HOME/my-MoS2"
sed -i "s|../data|$HOME/my-data|g" INPUT
abacus-2d spatial
```

参阅 [使用说明](USAGE.md) 切换方法。安装后仅运行 list 可以检查入口和配方，不会启动自洽。
