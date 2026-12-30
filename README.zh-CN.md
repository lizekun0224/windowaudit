# windowaudit 中文说明

[English](README.md) · [中文工作稿](manuscript/Window_Selection_CN.pdf) · [英文工作稿](manuscript/Window_Selection_EN.pdf) · [研究声明](DECLARATIONS.md)

在空间转录组或成像分析中，若先要求间质侧检出免疫信号，所有“只有上皮侧检出”的窗口都会被排除。信号越稀疏，这一选择越可能影响上皮侧份额。**windowaudit** 把局部总丰度和两侧相对分配分开估计，并检查更换筛选条件后结论是否稳定。

## 安装与试算

使用 R 4.1 及以上版本。在 R 中运行以下代码。

```r
install.packages(c("lpSolve", "remotes"))
remotes::install_github("lizekun0224/windowaudit", ref = "v0.1.1", upgrade = "never")
library(windowaudit)
expected_share(2, p = 0.5)
```

固定两个信号，两侧概率相等。只要任一侧有信号就纳入时，上皮侧预期份额是 1/2。要求间质侧有信号后降至 1/3，要求上皮侧有信号后升至 2/3。[图 1](manuscript/figures/Figure_1.pdf) 给出了推导示例和模拟结果。

在仓库根目录运行 `Rscript --vanilla examples/paired_windows.R` 即可完成合成数据示例。也可下载 [0.1.1 源码包](https://github.com/lizekun0224/windowaudit/releases/download/v0.1.1/windowaudit_0.1.1.tar.gz)，安装 lpSolve 后运行 `R CMD INSTALL windowaudit_0.1.1.tar.gz`。

## 如何使用

1. 先用组织结构定义窗口，再统计上皮侧 E 和间质侧 S 的目标计数及各自的面积或文库量。
2. 对每张切片运行 `audit_window()`。总丰度保留双零窗口。空间分配以任一侧有信号的窗口为主分析，另列要求 S 或 E 检出的两种结果。
3. 将同一量纲的切片结果交给 `audit_patients()`，先在患者内平均，再进行患者间比较。比较回归结果时使用对数优势比。
4. 用 `split_diagnostic()` 在原始点位拆分计数后汇入窗口。更换筛选方向和计数拆分用于评估敏感性。静态空间分配无法证明细胞迁移或趋化。
5. 0.1.1 会把发生分离等无法稳定估计的回归标为 `NA`。报告可估计样本数，保留原始窗口数量。

## 复现范围

| 内容 | 所需材料 |
|---|---|
| [图 1](manuscript/figures/Figure_1.pdf) | 仓库内脚本和依赖，可直接重算模拟 |
| [图 2](manuscript/figures/Figure_2.pdf) | 另需原研究的 Visium 派生数据。公开版只展示真实点位坐标和分析结果，省去病理底图 |
| [图 3](manuscript/figures/Figure_3.pdf) | 从 NIPMAP 和 Zenodo 另取公开细胞表后重算 |

详见[复现步骤](analysis/README.md)、[数据来源](analysis/DATA.md)和[版本核对](analysis/VALIDATION.md)。中英文文稿均为同一项研究的工作稿。项目名用于当前版本，个人署名、单位、贡献、经费、利益冲突和机构伦理认定尚待确认。

## 引用与联系

在 R 中使用 `citation("windowaudit")` 查看软件引用。问题请提交至 [GitHub Issues](https://github.com/lizekun0224/windowaudit/issues)，只附模拟示例。软件与自行编写的分析代码沿用 [GPL 第 3 版](LICENSE)。文稿、图及第三方数据的范围见[使用说明](NOTICE.md)。
