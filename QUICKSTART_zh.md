# 中文快速指南

本目录对应 2026-09-21 投稿定稿版，覆盖六张主图、六张补图的 59 个面板、图形摘要、Table 1、Tables S1–S4 和 Additional file 3 全部结果块。仅提供代码、配置和说明；数据及结果在运行时生成。

1. 在新 Conda 环境执行 `conda env create -f environment.yml`，然后 `conda activate crc-hlaii-publication`。本机验收使用原项目环境，未改动其软件。
2. 执行 `python run.py download --data-root /数据目录` 获取 21 份公共源文件，约 38.4 GB。下载直连，失败或校验不符会明确报错。受限来源的人工获取说明见 [数据说明](docs/data_acquisition.md)。
3. 执行 `python run.py check --data-root /数据目录` 核对版本、大小与 SHA-256。已有数据可按清单布局放置，或通过私人 `--input-map /映射.json` 指定原文件；请勿上传该私人映射。
4. 执行 `python run.py all --data-root /数据目录 --out-dir /独立运行目录` 完整重算。单独模块使用 `rna`、`protein` 或 `clinical`，只需要相应模块的源数据。
5. 三个模块分别完成后，先用 `python run.py prepare --out-dir /独立运行目录` 汇总绘图输入；完整运行 `all` 已包含该步骤。已有计算结果时使用 `python run.py figures --out-dir /独立运行目录` 重绘；加 `--figure 3 S3` 只重绘指定图。`tables` 生成全部表格，需先生成图形来源记录。
6. 执行 `python run.py validate --out-dir /独立运行目录` 验证；如持有本地冻结稿包，可加 `--reference-dir /冻结稿目录` 核对图像和 Excel 单元格。验收记录位于运行目录的 `logs/validation/`。

`publication/` 存放生成图表，`results/` 存放中间计算，`logs/` 记录运行过程。`python run.py steps` 列出全部步骤，`--steps` 支持在已有上游结果基础上重跑指定步骤。

不要改变原阈值、随机种子、抽样顺序或线程设置。RNA 深度定义、检验家族、临床负退缩值和区室覆盖均保留原口径。研究留出模型保持描述性结果。

公开仓库：[Elliott0114/crc-hlaii-macrophages](https://github.com/Elliott0114/crc-hlaii-macrophages)。克隆和维护步骤见 [仓库说明](docs/github_upload.md)。本地开发、数据和验收目录不属于公开仓库。
