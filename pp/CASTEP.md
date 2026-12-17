# 用 CASTEP 为 ABACUS 2D S8 生成配套原子数据

## 1　先决定要不要重新生成

只改晶格、真空层、超胞或空位，元素、赝势与价芯划分都没变时，可重复使用已有三件套。公开版不附赝势、增广数据或轨道。换元素时，每个新增元素准备如下文件。

| 文件 | 来源 | 用途 |
|---|---|---|
| X.upf | 本工具的 dual 目录 | PBE 模守恒离子势、芯密度和投影子 |
| X.upf.tb09 | 同一次转换的 dual 目录 | 芯动能密度、球内全电子与赝部分波、通道映射、UPF 指纹 |
| X_….orb | 另备 ABACUS 数值原子轨道 | LCAO 基组。必须能描述所选价态及半芯态，先对照收敛的平面波或更大基组结果 |

不能只凭一个 SG15 或其他 UPF 反推这套全电子数据。复制时保持原文件名、大小写、换行和字节内容。两种方案共用这一对文件，方案 B 的弱张量步骤要用到它。

**实测范围**　Materials Studio CASTEP 2017 的文本输出，标量相对论 Koelling-Harmon、PBE、带非线性芯修正的模守恒主势，冻结芯由完整闭壳层组成。其他版本即使有相同扩展名也需校验格式。没有覆盖 SOC、PAW、超软主势、无芯元素、开壳层冻结芯。二维 S8 仍限非磁性固定结构、有带隙的偶电子体系。能生成 C 数据并不意味着 S8 的方案 B 适合零隙石墨烯。

| 配方 | 本次实测 |
|---|---|
| C、Si、B、Zn、As | 主、辅助两次均正常结束，通过转换 |
| O、N、Mo、S | 主势正常。辅助计算输出 AE 波后在赝原子自检中失败。仅复现旧方法时按第 4 节操作 |
| W、Se | 需自行准备配对文件。未把旧的特殊流程列为可再生成配方 |
| 其他 | 第 6 节说明怎样增加和验证配方。没有自动猜参数的功能 |

## 2　环境与最小示例

在 Linux 或 WSL 的 Bash 中运行。CASTEP 环境需有可用授权，包里没有 CASTEP 可执行文件、授权文件或站点配置。可把生成放在有授权的机器，转换放在另一台，无需在 ABACUS 节点安装 CASTEP。转换实测 Python 3.10、NumPy 2.2.6、SciPy 1.15.3。不同 SciPy 的积分实现可能带来小差异。需要隔离环境时执行下列命令。

```bash
python3 -m venv "$HOME/pp-env"
source "$HOME/pp-env/bin/activate"
python -m pip install numpy==2.2.6 scipy==1.15.3
```

以下假设已按 INSTALL.md 安装集成包。单独下载工具包时把 PP 设为解压后 pp 目录的绝对路径。

```bash
export S8="$HOME/.local/opt/abacus-2d-s8"
export PP="$S8/pp"
export PATH="$S8/bin:$PATH"
export OPENBLAS_NUM_THREADS=1
python3 "$PP/pp.py" list
# 按本单位实际位置填写。已经加载环境时可仅指定可执行文件
export CASTEP_ENV=/path/to/castep_env.sh
export CASTEP_EXE=/path/to/castepexe.exe
# 环境脚本已定义 MS_INSTALL_ROOT 时，可 unset CASTEP_EXE 使用其 bin/castepexe.exe
python3 "$PP/pp.py" run Si C --work "$HOME/SiC-pp"
python3 "$PP/pp.py" check --work "$HOME/SiC-pp"
(cd "$HOME/SiC-pp/dual" && sha256sum -c SHA256SUMS)
```

run 会创建新目录，拒绝覆盖。SiC 这里只演示两种元素的数据生成，不附 SiC 轨道或能带基准。最终只取 dual/ 下的四个原子文件。保存整个工作目录以便追溯。

## 3　分步运行与集群

```bash
python3 "$PP/pp.py" init Si C --work job-SiC
cd job-SiC
# 环境变量同上，直接运行与 Slurm 提交二选一
bash generate.sh
# 或在该目录使用 sbatch -n 1 --wrap="bash generate.sh"
# 等作业正常完成再继续
cd ..
python3 "$PP/pp.py" convert --work job-SiC
python3 "$PP/pp.py" check --work job-SiC
```

跨机器时将 init 创建的目录整个传给 CASTEP 机器，在里面运行 bash generate.sh，再把整个目录原样传回。保留 .err 和日志。Slurm 用 --wrap，避免调度器复制脚本后路径变化。仅在本单位要求时设置 I_MPI_FABRICS=shm。入口使用单进程 -dryrun 和 write_otfg，原子数据生成不需要晶体自洽。原子任务的 600 eV 是导出模板参数，不能直接当成材料的收敛截断。

1. atoms/X 用主配方生成 X_OTF.usp、.beta、.pwave 与 X.castep，提供局域势、非局域投影、芯密度和价部分波。
2. native_core/X 再请求相同中性原子的冻结壳层全电子径向波，用来构造芯密度与芯动能密度。这个辅助势不进入晶体计算。
3. tools/transfer.py 转换单位与径向网格。在 radial/X/validation.json 中记录主辅本征值核对、芯波归一化、芯密度一致性和投影子傅里叶残差。tools/prepare_dataset.py 生成 pseudo/ 中间配对。
4. tools/prepare_sphere_projectors.py 添加球内加权对偶投影，新增通道离子强度为零。最终 dual/X.upf.tb09 首行应为 ABACUS_TB09_NC_SCALAR_V3 开头。check 查指纹、有限值、行数与双文件 SHA256。不要混用 pseudo 和 dual。

## 4　遇到辅助任务失败时

先检查 atoms/X、native_core/X 中的 run.log、*.err 和 X.castep。主任务失败、授权失败、文件缺失、未知错误都应排查后重做。默认严格模式会停止。仅当明确复现本次 O、N、Mo、S 的历史导出方法，且确认失败位于辅助 ion_atom_pseudo_scf_test，才使用下列命令在新目录重新运行。

```bash
ALLOW_CORE_EXPORT=1 python3 "$PP/pp.py" run B N --work bn-export
python3 "$PP/pp.py" check --work bn-export
cat bn-export/radial/N/validation.json
```

分步时在 generate.sh 和 convert 两步都设置 ALLOW_CORE_EXPORT=1。此选项仅处理已识别的辅助配置解析失败或 DSYGV 不收敛，仍要求输出完整且通过数值检查。auxiliary_status 会保留错误。它不能证明辅助赝原子测试通过。正式使用前请独立验证。遇到 dual.pending 表示转换未完整发布，保留日志，用新工作目录重试。不要用 python -O 或删除断言。

## 5　交给 ABACUS

以下接上面的 bn-export。先把自行取得且符合 STRU 文件名的 B、N 轨道放入 $HOME/my-orbitals。保留原有示例不动。在执行上一节的目录中运行。

```bash
cp -r "$S8/examples/hBN" myBN
cd myBN
sed -i "s|^pseudo_dir .*|pseudo_dir ../bn-export/dual|;s|^orbital_dir .*|orbital_dir $HOME/my-orbitals|" INPUT
abacus-2d all
cat OUT.2D-all/results.json
```

只跑一种可改用 abacus-2d spatial 或 abacus-2d B。换材料时编辑 STRU 的 ATOMIC_SPECIES，例如 Si 28.085 Si.upf 和 C 12.011 C.upf。NUMERICAL_ORBITAL 按相同顺序每行写一个实际 .orb 文件名。INPUT 改 pseudo_dir、orbital_dir、nbands、截断与混合参数。KPT 使用 Γ 中心二维网格。KPT_BAND 按实际倒格矢重写或移除。更多选项见 USAGE.md。先查 PBE 收敛和轨道质量，再比较两种方法。

## 6　新增未列出的元素

```bash
cp -r "$PP/recipes" my-recipes
cat my-recipes/Si.json
# 编写新的元素 JSON 后，把下行的 X 替换为该元素符号
python3 "$PP/pp.py" init X --recipes my-recipes --work job-X
```

- element 使用标准符号，文件名与之相同。primary 是本元素验证过的 CASTEP OTFG 主势字符串。应按实际价态选择半芯、局域通道、截断半径及投影数。auxiliary 要按同一中性原子输出全部冻结壳层 AE 波，按每个角动量从低到高排列。不要照抄相邻元素的半径。
- core_counts 按 s、p、d、f 顺序给出冻结的径向壳层数。Si 的 [2,1] 对应 1s、2s、2p，共 10 个芯电子。valence 每行为 [角动量, 同角动量通道从零起的序号, 大写轨道标签, 占据数]。Si 的两个条目是 [0,0,"3S",2] 和 [1,0,"3P",2]。Mo 的 4S 与 5S 序号分别为 0 和 1。结合主输出表核对通道次序、电子总数和原子序数。
- 主辅日志须匹配元素、配方、PBE、标量求解器与参考占据。程序核对冻结芯 AE 本征值差小于 2×10⁻⁷（日志单位）、芯波归一化误差小于 10⁻⁴、径向芯密度差小于 5×10⁻⁷ e/bohr、抽样 β 傅里叶相对残差小于 3×10⁻⁵。后者只核对原始投影子，不代表完整势误差。不要放宽阈值来强行出文件。
- 检查原子散射性质、异常低能态和半芯选择，再以同结构、相同价芯划分比较 CASTEP 原生 PBE 与 ABACUS 平面波 PBE，逐次收敛基组、真空、k 网格与截断。最后用目标 .orb 对照并检查带边轨道成分、带隙和能谷。对缺陷另作基准。通过文件检查不代表能带准确。


## 7　复测附件
validation.csv 记录本次九种元素的转换检查。hBN.csv 记录 6×6×1 网格和示例路径上的新旧带隙对照。N 使用第 4 节的辅助导出选项。新旧结果的差异小于 0.000001 eV，仅反映流程复现性。
