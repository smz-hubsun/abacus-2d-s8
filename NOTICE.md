# 非官方研究版声明 · Unofficial research distribution

本项目由 smz-hubsun 独立发布，基于 [ABACUS](https://github.com/deepmodeling/abacus-develop) 修改。未获得 ABACUS 官方背书或认证。项目名中的 ABACUS 仅用于说明上游来源与兼容性。问题请提交至本仓库。

This is an independently modified distribution of ABACUS. It is not an official release and is not endorsed or certified by the upstream project.

**修改版发布日期 / Modification date** 2026-12-17 · S8-PP

- ABACUS 计算核心增加二维 LmBJ、动能响应、球内修正、GLLB-SC 研究路径和固定轨道缓存。
- 新增运行入口、能带输出、方案 B 的 C 矩阵组装与重新对角化，以及 CASTEP 原子数据预处理脚本。
- 公开分发版省略测试数据、赝势、轨道及配对增广数据。CASTEP 需另行取得使用授权。
- Modified ABACUS sources and S8 workflow code are distributed under GNU LGPL v3. Original copyrights and third-party terms remain applicable. See [LGPL](LICENSE), [GPL](lib/GPL-3), [Libxc](lib/LICENSE-Libxc) and notices in the source tree.
- [Corresponding source and build instructions](https://github.com/smz-hubsun/abacus-2d-s8/releases/tag/s8-pp). No warranty is provided.
