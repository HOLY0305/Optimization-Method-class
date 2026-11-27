# 论文第 4 章实验协议

## 有限样本研究对象与设计

数据为二维合成 Gaussian 样本，分布为 `N(0, diag(1, tau))`。参数网格为 `tau = {0.2, 0.5, 0.8}`、`n = {60, 180, 540, 1620}`，每个组合生成 40 份独立数据，共 480 份。伪随机数生成器种子为 `20261105`。每个数据集在生成后按样本均值中心化，并从三中心总体固定构形初始化。聚类容量相等，每簇为 `n/3`。

固定中心时，将每个中心按容量展开成槽位，构造平方距离成本矩阵，再调用 `scipy.optimize.linear_sum_assignment` 求精确容量指派；固定分组后以簇内均值更新中心。相邻两次指派完全相同作为停止判据，最多 100 次指派更新。

## 观测量和阈值

沿归一化高模态 `(1,-2,1)/sqrt(6)` 计算中心形状投影振幅，以绝对振幅首次达到 `0.4` 作为描述性阈值命中。阈值受更早的探索性模拟启发，并在本次后续模拟前固定；研究未预注册。它不是理论局部谱的 `1/3` 分界。

`stabilization_iteration` 记录首次检测到相邻标签重复的指派调用；返回固定点状态是该序号前一轮中心更新。因此严格终态前命中定义为 `first_hit_iteration < stabilization_iteration - 1`；恰在返回终态首次命中则定义为相等。两类事件在逐数据集记录和汇总中分开。

命中比例以 40 份独立数据集为二项试验单位，报告 Wilson 95% 区间。条件命中迭代次数仅在严格终态前发生命中的数据集上定义，报告中位数及 5,000 次数据集 bootstrap 百分位 95% 区间。无命中组不定义条件中位数。

## 总体局部谱验证

总体谱脚本使用二维三等容量 Gaussian 总体模型，在 `tau = {0.2, 0.32, 1/3, 0.35, 0.5, 0.8}`、扰动幅度 `epsilon = {1e-2, 1e-3}` 和轴向、横向低模态、横向高模态三类单位切向方向上执行一次总体 Laguerre 更新，共 36 组。横向积分使用 800 点 Gauss–Legendre 求积，并以 1,600 点加密检查；容量权重以 `w3=0` 为规范，通过 Newton 型求根法满足两个独立质量约束。脚本计算实测单步扰动乘子，并写入总体谱 CSV 和图 7 的 PDF/SVG。执行命令：

```powershell
python experiments/population_spectrum_check.py
```

这会重做 36 组受控总体数值计算；读取归档 CSV 和图件不需要运行该命令。

## 阈值敏感性离线分析

`threshold_sensitivity.py` 读取已保存的 480 份高模态迭代轨迹和数据集级停止索引，对 `h = {0.2, 0.3, 0.4}` 重新计数严格终态前命中，输出 `results/threshold_sensitivity.csv`。它不重新生成有限样本、不执行 Lloyd 迭代，也不改变原有逐数据集记录。命令为：

```powershell
python experiments/lloyd_finite_sample/threshold_sensitivity.py
```

## 输出与论文对应

- `results/lloyd_finite_sample/escape_time_by_dataset.csv`：480 行数据集级首达与终态分类。
- `results/lloyd_finite_sample/escape_time_trajectories.csv`：每份数据逐次形状高模态振幅。
- `results/lloyd_finite_sample/escape_time_summary.csv`：12 组已保存汇总统计，论文图 4、图 5 的唯一绘图数据源。
- `results/lloyd_finite_sample/escape_time_metadata.json`：随机种子、参数、依赖版本及运行元数据。
- `results/population_spectrum_check.csv`：36 组总体扰动的实测乘子、理论值、误差和容量残差。
- `results/threshold_sensitivity.csv`：36 组阈值敏感性命中数与 Wilson 区间。
- `figures/population_spectrum/fig07_local_spectrum_verification.{pdf,svg}`：总体谱核验图。

有限样本默认复现路径读取并验证保存结果、重画图 4 和图 5。总体谱脚本是用于重新计算受控更新的可选流程。
