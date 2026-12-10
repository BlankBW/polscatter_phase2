# 海洋悬浮颗粒分类研究交接

## 接续位置 · 2026-12-10

**2S 形状仿真首版已交付。525 nm 配对算例通过数值验收，400–800 nm 的逐波长材料对照及五组形貌留出已归档。2D 等待现场采集。** 先看[525 nm 形状差值图](results/shapes_delivery_r03/shape_contrasts.png)、[同形石英与 PS 连续谱差](results/shapes_delivery_r03/direct_fragment_contrast.png)和[参考校正说明](docs/SHAPES.md)。下一步在 2D 登记真实光路、实际启用的激光、比色皿、相机曝光和增益。在搭好角度映射的前提下为有、无挡光两种状态拍匹配空白。尚无新批次实测 TIFF，12 月 1 日的结果仍是旧光路基线。

> 请继续阶段 2D。先读 STATE.md、docs/SHAPES.md 和 docs/RUNNING.md。按实际光路核对 525 nm 的无膜直射设置、水中角度映射及挡光环带，建新批次；采集或接收两天独立样品位空白，分别估计参考漂移与处理后特征的重复波动。

工程目录为 `D:\Desktop\polscatter_phase2`，本机已验证的解释器为 `.\.venv\Scripts\python.exe`（Python 3.12.13）。结果位于 `results/`。阶段一原始数据在另一目录，当前项目仅保存其回放核对结果。此次交接没有需要接管的已知在跑作业。

## 已确定的研究条件

- **题目与主线**：《基于连续谱光源小角散射光谱与偏振编码测量的海洋悬浮颗粒分类研究》。顺序为“测量物理量 → 提取特征 → 分类”。编码图案供未来解码，分类使用恢复出的物理量。一份独立制备的比色皿悬液构成一个分类样本，连续帧是重复观测。
- **接收光路**：已有实测为无膜、相机轴上、保留直射。2S 仿真配对计算该配置与挡住中心光斑的三个环带（0.25°–0.5°、0.5°–1°、1°–2°）。实测环带需登记直射光斑遮挡范围，标定水中角度到像素半径及两次曝光的强度比例。阶段一转台改变的是入射线偏振方向。
- **光源**：连续谱仿真使用 350–800 nm、默认 1 nm 步长。当前按单位入射光计算响应，实际宽谱光源的功率谱尚未录入。无膜实验为可扩展的离散激光线；[激光清单](config/lasers.csv) 当前登记 450、525、680 nm，525 nm 有阶段一实测，450 和 680 nm 为计划项。盘点后更新清单、中心波长和标定状态。
- **样品**：实验室已有 **1、10、500 µm 的 SiO₂ 球**，归为无机球形对照，晶型、孔隙和批次粒径分布待按标签核对。三分类标签是微藻（`algae`）、结晶石英粉泥沙代表（`quartz`）、聚苯乙烯微塑料（`PS`）。PS 球做标准样，同材质碎片做形貌留出。实验室使用过球等鞭金藻、新月菱形藻、亚心形扁藻，优先球等鞭金藻。当前藻类仿真为藻群代理，具体实验藻株尚待登记。
- **采购候选**：PS 球可询 GBW12030（体均粒径 7.976 µm），石英粉可询广东海科 HY-G7（典型体积中位径 8.54 µm）或江苏联瑞 NOVOPOWDER DC。三者是询购线索。本项目尚无到货记录和批次证书。[PS 标物](https://www.ncrm.org.cn/Web/Ordering/MaterialDetail?autoID=8286) · [广东海科](https://www.hicocorp.com/product-center/overview-of-silica-powder) · [江苏联瑞](https://novoray.com/index.php/product/index/id/14.html)
- **证据标准**：数据、公式、适用波段、引用和库版本要可追溯。详见 [SOURCES.md](docs/SOURCES.md)、[固定依赖](requirements.txt) 和[仿真配置](config/study.json)。默认 20 °C 蒸馏水、2° 水中接收半角、理想水平线偏振、粒径分布和浓度是设计假设。实际海水、接收几何和器件响应须单独表征。

## 现有结果与边界

**阶段一实测。** 无样品、无膜、525 nm，六组共 120 帧。以阶段一 v01 汇总为据，组内 AoLP 标准差为 0.021°–0.209°；22.5° 独立点相对角误差 +3.551°，超过预设 ±3°。回零 AoLP 改变 +1.609°，强度增加 1.27%，DoLP 从 74.94% 降至 69.62%。两组分别有 79 和 62 次外 ROI 像素触顶。阶段二代码已从原始 TIFF 回放并核对六组 Stokes 与触顶计数。无触顶复测和跨日空白仍待实物采集。[原始汇总](D:/Desktop/Polarization_Baseline_Kit/Phase1/20261201_R01/results/v01/summary.csv) · [回放结果](results/validation/phase1_replay.csv)

**阶段二仿真。** 24 个母场景，每个场景含三类和三个浓度条件，共 216 条悬液响应。全网格 451 个波长，三类共同有效范围为 400–800 nm，共 401 个波长。接收特征为表观透射率 Tapp 和归一化线偏振 q、u。按母场景分组，19 组用于训练，5 组（45 条响应）用于留出测试。同一母场景的浓度变体始终同组。[光谱数据](results/simulation/spectra.npz) · [角分辨结果](results/simulation/angular_spectra.npz) · [划分记录](results/classification/split.csv)

| 模型 | 留出宏 F1 | 单样品特征载荷（float32） | 桌面推理中位数 |
|---|---:|---:|---:|
| A　连续透射谱＋线性 SVM | 0.911 | 1,604 B | 5.9 µs |
| B　连续 Tapp、q、u＋线性 SVM | 1.000 | 4,812 B | 8.2 µs |
| C20　同 B，显式 PCA 保留 20 项＋线性 SVM | 1.000 | 80 B | 14.8 µs |
| D　三个候选激光波长的 Tapp、q、u＋线性 SVM | 0.956 | 36 B | 4.9 µs |

C20 由训练组交叉验证在 2、5、10、20 项中选出。相对 B，显式 C20 将每样品特征载荷缩小约 60 倍；仿射合并后分类推理中位数为 4.7 µs，需回传主成分时仍须计算投影。表中延迟来自同一台桌面机，涵盖特征到类别；原位整机延迟、功耗和光谱解码等待目标硬件实测。当前理想模型的 q 变化约为 9×10⁻⁶，u 恒为零，真实偏振增益要与跨日空白比较。D 的这次得分也来自仿真。现有 [A/B/C/D 详细指标](results/classification/metrics.csv)、[逐波长重建误差](results/classification/reconstruction.csv) 和[混淆矩阵](results/classification/confusion.csv) 可直接用于 2C。

## 分阶段交付与换窗节点

| 阶段 | 状态 | 本阶段结束的依据 |
|---|---|---|
| 1　无膜单波长基线 | 已完成首轮 | 原始数据与回放吻合，精度偏差和触顶已登记。复测转入 2D。 |
| 2A　物性与连续谱正演 | 已完成首版 | 已保存出处、三类及 SiO₂ 对照的计算结果、角分辨输出和[数值收敛检查](results/validation/numerical_convergence.csv)。 |
| 2B　分类与 PCA 开销 | 已完成首版 | 已导出四种方案、分组留出预测、重建误差、部署模型与桌面开销。 |
| 2C　仿真交付收尾 | 已完成 | 已从 2B 原表刷新并检查四幅图，核对 C20 预测与重建，完成[中文运行说明](docs/RUNNING.md)和[开题用仿真小结](docs/SUMMARY_2C.md)。 |
| 2S　三类颗粒形状配对 | 已完成 525 nm 数值验收，宽谱探索已计算 | 11 个材料×外形组合，网格、取向、角积分与球形极限合计 [30/30 通过](results/shapes_525_final/convergence.csv)。[输出与适用范围](docs/SHAPES.md)及[模板溯源表](results/shapes_525_paired_r01/spectral_shape_provenance.csv)。 |
| **2D　无膜光路复测与跨日空白** | **进行中，待现场采集** | 已交付现场记录单、空清单和建批命令，已用合成数据验证采后流程。旧批[三角度回放](results/phase1_retest_replay_r01/qc.json)联合质控未通过。新配置的角度精度和跨日空白波动待实测。[复测步骤](docs/RUNNING.md) |
| 2E　三类样品无膜采集 | 待 2D、样品 | 登记到货批次、藻株、介质与稀释；分天交错测三类，保存“暗场、前空白、样品、后空白”和原始 TIFF。用 reduce 导出样品级特征、质控及跨日空白表。 |
| 2F　仿真到实测、开题结果 | 待 2E | 预留完整日期及独立制样，比较纯仿真、纯实测、联合训练；报告每类召回率、偏振增益及 PS 碎片留出表现。把仿真结果与物理样品证据分别写入报告。 |
| 3　编码膜与原位验证 | 待器件与参考仪器 | 对齐接收条件，标定实际膜和相机的波段、偏振响应，特别核对 350–399 nm；比较解码物理量、分类变化，再上目标硬件测整机延迟、内存和功耗。 |

## 恢复工作所需的入口

代码流程、数据设计及目录中每类文件的用途见[工程逻辑与文件导读](docs/PROJECT_GUIDE.md)。

**2S 数值与软件验收记录（2026-12-10）**

- 对 3 µm 等体积三类颗粒，以同材料球形和两种材料共享的同一碎片为对照。在 525 nm 单独加密体素网格、均匀随机取向和孔径积分，并核对球形极限。网格由 24/36 逐步加密，最后的碎片和薄片取 64/80，盘形藻取 48/64，其余 ADDA 非球形取 36/48，取向比较 16/32。预设消光及环带强度相对差 ≤5%，偏振保留率绝对差 ≤0.002。[验收记录](results/shapes_525_final/acceptance.json) · [各材料的 525 nm 几何及维度](results/shapes_525_paired_r01/shape_provenance.csv)
- 五个独立母场景共 55 个材料×模板组合、165 个浓度条件，加入理想采集和每组 12 次噪声重采样，得到 2,145 条校正响应。波段为 400–800 nm，401 个波长，每点 12 个通道。探索网格和四个取向计算的 950 项检查中，342 项超过 525 nm 定稿的同一组阈值。7 个锚点之外的 3 个独立波长，环带强度插值相对误差中位数 3.72%，最大 41.65%。[宽谱数据重建脚本](rebuild_survey_features.py) · [插值核查](results/shapes_spectral_survey_r01/spectral_interpolation_check.csv) · [快速网格验收记录](results/shapes_spectral_survey_r01/acceptance.json)
- 两种实测入口均在扣暗后做空白校正，并将独立样品位空白的特征波动与参考光漂移分表保存。前、后参考偏振过弱时标记偏振通道无效。十二项自动化测试通过，覆盖历史球形极限、三类分组、弱参考、空白漂移分离，以及合成 TIFF 的挡光环带强度与实际 PS 碎片批次留出标记。[采集清单](templates/shape_acquisition.csv) · [运行和判读](docs/SHAPES.md)
- 对五个母场景按组留一，核对 90 项训练及 15,120 条逐样品预测。含噪训练的透射、加环带强度、再加偏振方案的平均宏 F1 依次为 0.720、0.780、0.813。按完整形状家族从训练剔除后，全通道模型对同形石英/PS 块状碎片的准确率为 61.7%，对 PS 薄片为 18.3%。此为快速宽谱数据上的探索结果。[分组及形貌留出](results/shapes_delivery_r03/grouped_summary.csv) · [直接求解的 15 组球形连续谱](results/shapes_delivery_r03/direct_sphere_spectra.npz) · [快速与加密 525 nm 差异](results/shapes_delivery_r03/survey_against_refined_525.csv)
- 未取得匹配实测空白、实际颗粒显微尺寸及 PS 碎片实测批次。最薄方向的厚度、各材料形貌分布、石英各向同性近似和相机噪声参数是设计假设。历史 216 条球形结果保存在原目录。
- 同一 3 µm 碎片的石英、PS 在 400–800 nm 每 1 nm 直接求解，共 802 个材料×波长组合，在十个已有直接求解波长逐元素核对了各角度的 Mueller 子矩阵。此宽谱对照使用 24 格、4 个取向；7 个锚点的插值对两种材料造成的最大环带强度相对误差分别为 25.39% 和 28.45%。[运行记录](results/shapes_direct_fragment_r02/run.json) · [材料差及设计噪声图](results/shapes_delivery_r03/direct_fragment_contrast.png) · [逐波长材料差](results/shapes_direct_fragment_r02/direct_quartz_minus_PS.csv)

**2D 台前准备记录（2026-12-09，文档与软件核对日期）**

- [三页 A4 现场记录单](output/pdf/phase2d_bench_record.pdf)已逐页检查。[空清单示例](templates/phase2d_525/acquisition.csv)提供两天、单条计划激光的保存位置；[建批脚本](prepare_2d.py)支持多条波长。[中文运行说明](docs/RUNNING.md)给出实际批次的建档、TIFF 放置、相机参数核实、角度分析和跨日汇总步骤。
- 项目全部 6 项测试通过。[2D 流程测试](tests/test_2d_preparation.py)使用临时合成 TIFF 从命令行走通建批、角度复测和空白处理，核对零误差、暗场触顶判定、两条线各两个有效日期的参考强度和 q、u 标准差。测试数据随临时目录清理。
- 遗留项为现场设备及介质盘点、实际配置编号、525 nm 新批次暗场与三角度、每条启用激光至少两个有效日期的匹配空白。日期、实测中心波长、相机标定状态及验收值在采集后据实更新。当前没有运行中的采集或分析作业。

**2C 验收记录（2026-12-08）**

- 复用 2B 的指标、混淆计数、重建误差与选模记录。首轮审图后调整了开销图中相邻模型的显示。定稿为[混淆矩阵](results/figures_2c_r02/confusion.png)、[PCA 维数](results/figures_2c_r02/pca_tradeoff.png)、[逐波长重建](results/figures_2c_r02/reconstruction_spectrum.png)、[桌面开销](results/figures_2c_r02/deployment_tradeoff.png)。计时取自原始 2B 运行。
- 实跑 `predict` 加载 2B 的显式 C20。核对 216 个样品编号、三类决策分数及标签，按编号匹配 45 条留出记录，45/45 与 2B 一致。导出 float32 系数形状 216 × 20，重建谱形状 216 × 401 × 3。以相同 float32 输入精度重算留出集 401 × 3 个 RMSE，和原表的最大绝对差为 0。项目全部 5 项自动化测试通过。[本轮预测](results/predict_check_r01/predictions.csv) · [系数](results/predict_check_r01/scores_float32.npy) · [重建谱](results/predict_check_r01/reconstructed.npz)
- 2D 接续证据为[激光清单](config/lasers.csv)、[相机配置](config/camera.json)、[阶段一回放](results/validation/phase1_replay.csv)和[采集清单](config/acquisition.csv)。450、680 nm 仍是计划项，三条线的实测中心波长字段均为空。待确认实物、完成零触顶复测并取得跨日空白，才能将 q 的仿真变化与实际波动比较。

在工程根目录使用 PowerShell。前两条是快速自检；后三条示范已有流程，复现时使用新的结果目录名。

```powershell
.\.venv\Scripts\python.exe phase2.py --help
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
.\.venv\Scripts\python.exe phase2.py simulate --out results/simulation_r02
.\.venv\Scripts\python.exe phase2.py classify results/simulation/spectra.npz --out results/classification_r02
.\.venv\Scripts\python.exe phase2.py predict results/classification/C20.npz results/simulation/spectra.npz --out results/predict_check_r02
```

- **仿真与开销**：主入口 [phase2.py](phase2.py)，参数见 [study.json](config/study.json)，逐项结果见 [metrics.csv](results/classification/metrics.csv)。绘图函数在 [figures.py](polscatter/figures.py)。只调整图形时复用 CSV，以保留原来的计时数据。
- **相机与实测**：[相机配置](config/camera.json) 沿用阶段一的马赛克排列和 ROI，各波长增益待标定。[采集清单](config/acquisition.csv) 目前只有表头。`reduce` 读取原始 TIFF 清单，`transfer` 读取仿真与实测的两个数据集，并要求指定留出日期。迁移流程已有测试夹具覆盖，尚无三类物理样品的盲测结果。
- **状态更新**：下一次交接改写顶部的接续位置和提示词，更新阶段表，并附新增产物、测试结果及未完成项。在面向用户的回复中提醒打开同一项目的新对话。

