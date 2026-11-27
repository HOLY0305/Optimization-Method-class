# 固定容量 Lloyd 课程论文复现材料

[English](README.md) | [简体中文](README.zh-CN.md)

本仓库提供课程论文《固定容量 Lloyd 算法的优化建模与局部稳定性分析》的第 4 章复现代码和已保存的合成数据。完整单栏论文 PDF 与七张正文插图见 [`paper/`](paper/)，插图提供可编辑 SVG 和 300 dpi PNG；图 1 和图 7另提供矢量 PDF。

## 环境

- Python 3.13.9（有限样本模拟归档运行所用版本）
- 安装依赖：

```powershell
python -m pip install -r requirements.txt
```

## 使用已保存的有限样本结果

在仓库根目录运行：

```powershell
python checks/verify_saved_results.py
python scripts/plot_paper_figures.py
python experiments/lloyd_finite_sample/threshold_sensitivity.py
```

第一条命令校验 480 条逐数据集记录、严格终态前命中与终态命中的分类边界，以及 12 组汇总结果；不会重跑模拟或重算置信区间。第二条从已保存的汇总 CSV 绘制图 4、图 5。第三条从已有 480 份轨迹离线重算三个阈值的命中数，生成 `results/threshold_sensitivity.csv`，不重跑有限样本模拟。

## 总体局部谱数值核验

运行：

```powershell
python experiments/population_spectrum_check.py
```

脚本针对 6 个横向方差、2 个扰动幅度和 3 个模态执行共 36 组受控总体更新，输出 `results/population_spectrum_check.csv` 及图 7 的 PDF/SVG 文件。此命令会重新执行这 36 组总体数值计算；论文归档结果已保存在仓库，无需运行该命令即可查看论文与结果。

## 可选：重跑有限样本模拟

如需按固定随机种子重新生成 480 份数据，可运行：

```powershell
python experiments/lloyd_finite_sample/escape_time_study.py
```

该脚本会覆盖 `results/lloyd_finite_sample/` 下的有限样本 CSV 与元数据。重跑后可再次运行已保存结果校验、绘图和阈值离线分析命令。

## 仓库内容

```text
checks/        校验已保存的有限样本记录和汇总结果
docs/         实验协议与数据字典
experiments/   有限样本模拟、总体谱核验和阈值离线分析
figures/       实验图与总体谱核验图
paper/         最终单栏论文 PDF 及七张插图的 SVG/PNG 源文件
results/       已保存的有限样本与总体谱 CSV
scripts/       根据已保存汇总结果绘制论文图表
```

实验设计、停止规则、阈值定义、字段和统计区间见 [`docs/PAPER_EXPERIMENT_PROTOCOL.md`](docs/PAPER_EXPERIMENT_PROTOCOL.md) 与 [`docs/DATA_DICTIONARY.md`](docs/DATA_DICTIONARY.md)。

所有实验数据均为合成 Gaussian 样本及其算法轨迹，不含个人数据。阈值 `0.4` 受早期探索性模拟启发，在后续模拟前固定，未预注册；它是描述性指标，不等同于总体局部谱的 `1/3` 分界。有限样本结果不作为总体局部稳定性结论的证明。

Python 代码采用 MIT 许可证，见 [`LICENSE`](LICENSE)。论文 PDF、合成数据、图件和文档采用 CC BY 4.0，见 [`DATA_LICENSE.md`](DATA_LICENSE.md)。
