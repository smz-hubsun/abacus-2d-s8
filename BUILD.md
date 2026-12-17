# S8 对应源码
请下载 [完整源码压缩包](https://github.com/smz-hubsun/abacus-2d-s8/releases/download/s8-pp/ABACUS-2D-S8-source.tar.xz) 并解压。GitHub 自动生成的源码快照不含 Libxc 源码归档。
在 Ubuntu 22.04 x86_64 下先按 INSTALL.md 准备运行依赖。源码包可独立从 Libxc 源码构建。若已下载运行包，也可将其 lib/libxc.so.9 复制到本目录的 lib/ 并建立 libxc.so 链接，跳过下方 Libxc 解压至安装的四行命令。请在解压后的本目录中运行。

```bash
sudo apt install -y build-essential gfortran cmake libopenmpi-dev libelpa-dev libscalapack-openmpi-dev libfftw3-dev libopenblas-openmp-dev
mkdir libxc-source
tar xzf lib/libxc-5.2.3-source.tar.gz --strip-components=1 -C libxc-source
cmake -S libxc-source -B xcbuild -DCMAKE_INSTALL_PREFIX="$PWD" -DCMAKE_INSTALL_LIBDIR=lib -DBUILD_SHARED_LIBS=ON -DENABLE_FORTRAN=OFF
cmake --build xcbuild -j4 && cmake --install xcbuild
JOBS=4 bash build-source.sh
cp build/abacus_basic_para bin/abacus
cp build/scheme_b bin/scheme_b
python3 pp/pp.py list
```
源码目录包含计算所需的 ABACUS 源文件与构建配置，省去上游测试数据。S7 的 ABACUS 计算核心保持不变，S8 新入口和 C 端网格处理见 tools/run.py、bin/abacus-2d 和 scheme_b.c。该源码附包的重建步骤未在全新系统独立重跑。
