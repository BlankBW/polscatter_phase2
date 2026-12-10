# 海洋悬浮颗粒的光谱与偏振分类

本项目用连续透射谱、小角散射强度和线偏振比较微藻、石英和聚苯乙烯微塑料。阶段 2C 保存了 216 条球形基线，阶段 2S 加入等体积形状对照、挡光环带、相机噪声和参考校正。阶段 2D 的现场记录单与处理流程已就绪，新的角度标定、独立空白和真实颗粒测量待采集。

| 要做的事 | 从这里开始 |
|---|---|
| 阅读全项目研究结果 | [2026-12-10 中文总结（Word）](docs/项目研究结果总结_2026-12-10.docx) |
| 查看非球形石英、PS、双层藻配对和挡光环带实验 | [525 nm 配对图](results/shapes_delivery_r03/shape_contrasts.png) · [同一碎片材料差](results/shapes_delivery_r03/direct_fragment_contrast.png) · [仿真与运行说明](docs/SHAPES.md) · [形状与求解器来源](docs/SOURCES.md) |
| 第一次读代码，了解模型、数据和每个文件的用途 | [工程逻辑与文件导读](docs/PROJECT_GUIDE.md) |
| 接续研究、查当前阶段和待办 | [项目交接](STATE.md) |
| 运行仿真、调用模型、重画图表或分析实测数据 | [中文运行说明](docs/RUNNING.md) |
| 查看开题结果和适用条件 | [2C 仿真小结](docs/SUMMARY_2C.md) |
| 核对物性、公式、数据与软件来源 | [来源索引](docs/SOURCES.md) |
| 准备 2D 采集 | [可打印记录单](output/pdf/phase2d_bench_record.pdf) · [空清单](templates/phase2d_525/acquisition.csv) |

`results/` 保存各阶段正式输出。为便于追溯，也收录了 `.cache/simulation-initial/`、`.cache/classification-initial/` 中的早期版本，以及 PDF 生成源码。根目录之外的阶段一原始 TIFF 单独存放，本项目含其回放记录。本机虚拟环境和软件缓存由 Git 忽略，依赖版本在 [requirements.txt](requirements.txt) 中。
