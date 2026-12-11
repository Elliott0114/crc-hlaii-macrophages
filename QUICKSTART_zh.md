# 中文快速指南

从 [Figshare](https://doi.org/10.6084/m9.figshare.34276665) 下载数据包。装好环境后，在仓库根目录执行以下命令，选择仓库外尚未创建的输出目录。程序核验输入，重算七张汇总表，检查局部匹配和绘图数据，随后在 `art/` 中生成 **Fig. 1–6 和 Fig. S1–S8**。主图输出 600 dpi TIFF 和 PDF，补图逐张输出 PDF。使用 Arial 常规体和粗体可保持原稿排版。[绘图说明](publication/plots/README.md)列出了字体替代和单图运行方式。

    python publication/check_release.py /路径/CRC_macrophage_HLA-II_supporting_data.zip /路径/新输出目录 --figures

本流程兼容 Figshare v2 和 v1。数据包内的说明记录的是发布数据时的分析版本。仅重绘图件无需下载原始队列，重新拟合各队列的步骤见[复现指南](docs/revision.md)。

修回包含五个入口。`atlas` 使用原 RNA 流程产生的细胞矩阵。`external-rna` 从两个 GEO 队列的公开计数重新拟合。`spatial` 用公开 CODEX 表达和坐标重新拟合分类器。`clinical-validation` 对接 PICC 配对组织表达和试验原始病理表。`replay` 从 CRC_macrophage_HLA-II_supporting_data.zip 中的分析单位测量复算状态、空间和治疗等效应。输出目录由运行者指定。

1. 在新 Conda 环境执行 `conda env create -f environment.yml`，然后 `conda activate crc-hlaii-publication`。本机验收使用原项目环境，未改动其软件。
2. 执行 `python run.py download --data-root /数据目录` 获取 21 份公共源文件，约 38.4 GB。下载直连，失败或校验不符会明确报错。受限来源的人工获取说明见 [数据说明](docs/data_acquisition.md)。
3. 执行 `python run.py check --data-root /数据目录` 核对版本、大小与 SHA-256。已有数据可按清单布局放置，或通过私人 `--input-map /映射.json` 指定原文件；请勿上传该私人映射。
4. 执行 `python run.py all --data-root /数据目录 --out-dir /独立运行目录` 完整重算。单独模块使用 `rna`、`protein` 或 `clinical`，只需要相应模块的源数据。
5. 三个模块分别完成后，先用 `python run.py prepare --out-dir /独立运行目录` 汇总绘图输入；完整运行 `all` 已包含该步骤。已有计算结果时使用 `python run.py figures --out-dir /独立运行目录` 重绘；加 `--figure 3 S3` 只重绘指定图。`tables` 生成全部表格，需先生成图形来源记录。
6. 执行 `python run.py validate --out-dir /独立运行目录` 验证；如持有本地冻结稿包，可加 `--reference-dir /冻结稿目录` 核对图像和 Excel 单元格。验收记录位于运行目录的 `logs/validation/`。

`publication/` 存放生成图表，`results/` 存放中间计算，`logs/` 记录运行过程。`python run.py steps` 列出全部步骤，`--steps` 支持在已有上游结果基础上重跑指定步骤。

不要改变原阈值、随机种子、抽样顺序或线程设置。RNA 深度定义、检验家族、临床负退缩值和区室覆盖均保留原口径。研究留出模型保持描述性结果。
