# 阶段 2S · 颗粒形状、挡光环带与参考校正

## 已计算的结果

| 研究问题 | 可打开的结果 | 读数范围 |
|---|---|---|
| 只改外形，信号怎样变化？ | [525 nm 配对图](../results/shapes_525_paired_r01/shape_contrasts.png) · [逐环带数值、数值误差和设计噪声](../results/shapes_525_paired_r01/shape_contrasts.csv) | 3 µm 等体积直径，中间面数密度 0.002 µm⁻²。曲线给出每种外形减同材料球形。 |
| 几何完全相同时，材料差是多少？ | [525 nm 同一碎片石英减 PS](../results/shapes_525_paired_r01/shared_fragment_material_contrast.csv) | 三档面数密度、同一体素模板及取向。 |
| 同一碎片在连续谱上是否有材料差？ | [逐纳米材料差图](../results/shapes_delivery_r03/direct_fragment_contrast.png) · [含噪、参考校正后的两种材料](../results/shapes_delivery_r03/direct_fragment_referenced.npz) · [每个波长的直接解](../results/shapes_direct_fragment_r02/paired_direct.npz) | 固定一个 3 µm 碎片，石英和 PS 各算 401 次。两个材料在 10 个已有波长的 Mueller 子矩阵逐元素通过复核。数据按材料、面数密度、重复、波长、通道排列，重复 0 为理想值。 |
| 形状和数值精度如何核对？ | [55 个材料与几何组合的来源、厚度与轴比](../results/shapes_525_paired_r01/spectral_shape_provenance.csv) · [525 nm 收敛明细](../results/shapes_525_final/convergence.csv) | 几何尺寸为代理值。525 nm 的 30 项检查均通过预设阈值。 |
| 快速宽谱插值误差有多大？ | [独立波长核查](../results/shapes_spectral_survey_r01/spectral_interpolation_check.csv) · [带噪特征重建脚本](../rebuild_survey_features.py) | 五个母场景、三档面数密度、401 个波长、12 个校正通道。强度误差指标先取同一算例各环带的最大相对差，165 个独立检验点的中位数为 3.72%，最大 41.65%。 |
| 已知球形解在整个波段怎样核对？ | [15 组球形的 401 点直接解](../results/shapes_delivery_r03/direct_sphere_spectra.npz) · [插值偏差](../results/shapes_delivery_r03/direct_sphere_spectral_check.csv) · [525 nm 快速与加密网格比较](../results/shapes_delivery_r03/survey_against_refined_525.csv) | 球形各波长环带强度插值误差的中位数为 2.56%，最大 33.17%。525 nm 圆钝石英的快速与加密网格、取向组合相差最高 62.6%。 |
| 全谱分类对新形状怎样？ | [五折汇总](../results/shapes_delivery_r03/grouped_summary.csv) · [每折各类召回](../results/shapes_delivery_r03/exploratory_verified_scores.csv) · [逐条预测](../results/shapes_delivery_r03/exploratory_verified_predictions.csv) | 带噪训练的宏 F1 均值为 0.720（透射）、0.780（加环带强度）、0.813（再加偏振）。全通道模型在整类剔除后，对同形石英/PS 碎片的准确率为 61.7%，对 PS 薄片为 18.3%。两项都是带噪的形貌留出仿真。 |

在 525 nm 的 1°–2° 环带，PS 薄片相对于等体积 PS 球的净强度增加了入射参考的 0.503 个百分点。两组独立采集之差的设计噪声标准差为 0.0128 个百分点，加密计算的变化量为 0.00232 个百分点。同一对照的平行保偏率差为 −0.000389，网格、角度与取向加密引起的差值变化量为 0.000572。这组计算支持先用强度检验实物薄片效应。现有数值和假定的噪声水平仍不足以判定这组小角保偏率差。

固定同一碎片时，7 锚点插值与各波长直接解的环带强度最大相对偏差为石英 25.39%、PS 28.45%。两者均使用快速网格。另在 525 nm、0.002 µm⁻²、1°–2° 环带直接比较求解精度，石英减 PS 的净强度差在快速网格为 0.00004696，加密后为 0.00014389，单位都是未挡光空白强度。定量比较 525 nm 的材料差请用加密算例。[每个材料的插值误差](../results/shapes_direct_fragment_r02/interpolation_error.csv) · [加密材料差](../results/shapes_525_paired_r01/shared_fragment_material_contrast.csv)

## 运行与复现

公开仓库提供宽谱光学核、样品元数据和定稿预测。运行 `python rebuild_survey_features.py results/shapes_spectral_survey_r01` 可从这些归档重生成约 73 MiB 的 `referenced.npz`，无需重新运行 ADDA 或 T-matrix。

主程序使用项目原有 Python 环境。球形使用 Scattnlay 2.4。均匀旋转椭球通过独立 Python 环境调用 PyTMatrix 0.3.2 的 Mishchenko Fortran 核；本机验证环境为 conda-forge win-64 的 Python 3.9，包构建号 `py39h0a136a2_2`。ADDA 用作者发布的 v1.4.0 win64 顺序版，保留可执行文件旁的 FFTW DLL。原版 zip 的 SHA-256 是 `36fa1a2bb17db183d00dad333de79739a5636be4947aeb571ea6a70db5129857`。[官方 ADDA 下载](https://github.com/adda-team/adda/releases/tag/v1.4.0) · [PyTMatrix 源码](https://github.com/jleinonen/pytmatrix)

```powershell
$py = '.\.venv\Scripts\python.exe'
$env:TMATRIX_PYTHON = 'D:\Software\Anaconda\envs\polscatter\python.exe'
$env:ADDA_EXE = (Resolve-Path '.cache/shape-solver/adda-1.4.0/win64/adda.exe').Path
& $py phase2.py shapes --mode pilot --workers 8 --out results/my_shapes_525
& $py phase2.py shapes --mode survey --pilot results/my_shapes_525 --workers 8 --out results/my_shapes_survey
& $py phase2.py shapes --mode paired-spectrum --pilot results/my_shapes_525 --survey results/my_shapes_survey --workers 8 --out results/my_fragment_spectrum
& $py phase2.py shape-report results/my_shapes_525 --survey results/my_shapes_survey --paired-direct results/my_fragment_spectrum --out results/my_shapes_report
```

每次使用新的结果目录。设计见 [shapes.json](../config/shapes.json)，光学常数来自 [study.json](../config/study.json)。可用 `--design` 或 `--optics` 指定另存版本。ADDA 单次取向计算成功后缓存到 `.cache/shape-kernels/`，键包含材料、几何、波长、等体积粒径、角节点、取向和求解器二进制摘要。中断后用原命令与相同设计重新运行即可复用这些结果。

- `pilot` 在 525 nm 和 3 µm 等体积直径下，对三类做 11 个材料×模板组合。改变外形时，同一列的颗粒面数密度（单位 µm⁻²）固定。石英和 PS 使用同一共享碎片；PS 标准球与石英等体积计算球分别给出类内基准。SiO₂ 实验对照保持独立。
- `survey` 建立 5 个母场景，等体积直径为 3–4 µm，几何种子随母场景改变。直接解 7 个光谱锚点及 3 个独立检验波长。在锚点间线性插值消光和环带积分截面，再在 400–800 nm 每 1 nm 合成带参考的光学测量。查 `spectral_interpolation_check.csv`，其中保留直接求解与插值的差。此模式使用快速网格和 4 个取向，性能表为探索结果。
- `spectrum` 逐波长直接调用求解器，需要相同配置、同一 ADDA 的通过验收的 pilot。相同参数调用时将上例的 `--mode survey` 换为 `--mode spectrum`，另取新输出目录。此路径比锚点探索昂贵。项目的连续谱为单位入射光设计，实际激光线和相机谱响应另行记录。
- `paired-spectrum` 固定第一个母场景的 3 µm 共享碎片，石英和 PS 各在 401 个波长解一次。体素网格与四个取向和探索数据相同，用来分离波长插值误差。程序用已直接求解的十个波长逐元素复核 Mueller 子矩阵。`paired_direct.npz` 保存两种材料的矩阵及各环带积分，`direct_quartz_minus_PS.csv` 给出三档面数密度的材料差。525 nm 加密求解和快速网格的偏差另见 `survey_against_refined_525.csv`。

## 光学量与判读

先求介质内波长和复相对折射率。模板参数是无量纲半轴比例，记录实际离散尺寸、等体积直径、几何种子、材料、求解器及双层藻核体积分数。棱角形状由可复现的平面切割生成，圆钝形状再与椭球相交。切面关于一个平面镜像对称。ADDA 的等体积半径设置使每次网格加密仍保持体积。默认石英沿用普通光标量折射率，未对晶体光轴和双折射做建模。

不同取向按 SO(3) 均匀分布的 Sobol 序列取样。在散射平面内聚合 Mueller 矩阵，再对接收孔径旋转到共同相机轴并作完整方位积分。对于本设计的镜面对称形状和各向同性取向，环带强度核是 M11，线偏振保留核是 (M22+M33)/2。球形极限的 M22=M11。按 2π sinθ dθ 求积后组合颗粒面数密度和单次散射衰减。净环带通道仅包含 0.25°–0.5°、0.5°–1°、1°–2°；轴上总量另含直射光与 0°–2° 全部散射。角度均指水中接收角，内外边缘目前是设计值。

每组观测先模拟四偏振通道的暗场、前空白、样品和后空白，加入公共光源变化、组内功率波动、泊松光子涨落、读出噪声、量化及触顶检查。参数均为设计假设。每种几何、浓度有一个理想响应与 12 个噪声重复。连续帧和噪声重采样都属于原母场景。所有模型只读取以下校正结果。

| 输出 | 计算含义 |
|---|---|
| Tapp、parallel、perpendicular | 扣暗后，取样品/前后空白平均强度。将样品线偏振旋到空白参考轴并除以空白线偏振度。偏振参考过弱时保留有效强度。 |
| 各环带 I、Q、U | 在同一环带对经扣暗的样品与匹配空白做 Stokes 差。I 除以未挡光空白强度，平行、垂直分量旋轴后除以未挡光空白线偏振幅值。允许带噪的净散射为负，从而保留零均值背景波动。 |
| shape_contrasts | 在相同材料和面数密度下减去该材料的球形结果。图中阴影是两组独立模拟采集之差的 1 个标准差，误差棒是加密造成的变化量，均不代表实测置信区间。另表 shared_fragment_material_contrast 给出同一碎片上石英减 PS 的差值。 |

定稿图上排为净强度差，下排为环带内平行偏振保留率差（参考轴上的净 Q / 净 I，再除以入射空白的线偏振度）。数值来自先合并 Stokes 再求比。分母的预期净强度小于等于设计空白噪声的 3 倍或带噪重复出现非正分母时，以叉标出，只报告理想值及数值误差。源光功率在同一次挡光采集的各环带之间共享。此处的相机参数与噪声带并非实测。

要在不运行外部求解器的情况下重新生成图和参考处理数据，用 `phase2.py shape-report PILOT --survey SURVEY --out NEW_DIR`。PILOT 应含 `refinement_kernels.npz`；可另加 `--measured-blanks CSV` 更新有数据的实测误差棒。报告同时用加密的 525 nm 结果独立核对探索网格，并在每个母场景、每类球形材料的全部 401 个波长上重新直接求解，量化线性插值误差。

`mueller.npz` 保存直接求解波长上的线偏振 I/Q/U 子矩阵（µm²/sr）及环带截面（µm²）；`referenced.npz` 保存独立版本的特征面板 `shape-reference-v1`。在探索模式下两个波长网格不同。用 `cases.json` 对矩阵的第一轴，用 `samples.csv` 对特征数组的第一轴。逐项的截面、方位、网格、角度精度检查看 `convergence.csv`。默认判据是相邻精度下的环带强度及消光相对差 ≤5%、各环带线偏振保留率绝对差 ≤0.002；这两个预设数值是计算接受标准。更微弱的效应还需逐项比较其自身与误差棒的大小。

训练验证使用母场景整组留一，比较仅透射、增加环带强度、再增加偏振。理想训练、带噪训练使用相同的带噪留出样品。碎片专项结果另将整个共享碎片或薄片形状家族从训练排除，报告该子集准确率及有样本的类别召回。实际 PS 碎片批次留给独立实测验证。

定稿的 2S 分类器使用线性 C-SVC（C=1、容差 0.001、一对一多分类）。标准化参数仅由当折允许训练的样品估计，线性核为标准化特征的内积。每次训练的最大二分类迭代数和实际训练、测试行数均写入结果。相同母场景、面数密度、几何与噪声副本的来源可由预测表的样品行号对应到 `samples.csv`。

## 实验归约与空白对照

`phase2.py reduce` 用于只有直射配置的清单。新 `spectra.npz` 标为 `blank-linear-v2`；`measurements.csv` 同时保存原始 q、u 和校正后的 parallel、perpendicular。历史绝对偏振模型与新相对偏振特征有不同口径，加载时检查版本。老模型及旧结果仍可按历史数据回放。

`phase2.py reduce-shapes MANIFEST --camera CAMERA --out NEW_DIR` 读取成对的保留直射和挡光原始 TIFF。清单每行对应一份独立制样的一条激光线，见[空清单](../templates/shape_acquisition.csv)。按每种几何分别填写 dark、blank_before、sample、blank_after 的文件匹配路径。每组默认至少 20 帧，独立空白在样品位置重新放置，标签填 blank。阻挡和直射测量使用相同介质、入射偏振与登记的配置。

逐波长相机配置在原配置上补充 `center_xy_px`（原图像素中心坐标）、`ring_radii_px`（现场校准的五个半径，自 0 起）、`ring_edges_water_deg`（对应的水中角度）和 `blocked_to_direct_scale`（将挡光读数换算至直射曝光及增益的乘数）。`min_s0_dn` 在此入口为全孔径求和后的强度下限。ROI 须覆盖完整圆孔径。相机在角度映射平面时才能给像素指定散射角。测量前后保持像素映射和相位排列一致。程序按完整 2×2 分析器单元的中心选环，对每一相位通道求和，然后复用仿真的参考处理函数。

待有实测时，向 pilot 命令传 `--measured-blanks path/to/measurements.csv`。文件应为同一配置至少两天的 525 nm 独立样品位空白，只叠加对应环带的测量波动。独立空白给出系统基线，真实样品的制备与沉降波动需另采重复样品。

三类物理样品在清单中登记 `shape` 和 `material_batch`，PS 标准微球填 `sphere`。PS 碎片或薄片的整批输出标为 `split_role=blind_morphology`；同一制备组或同一物料批次横跨开发与形貌留出会触发检查。空白及对照标为 `qc_only`。保留日期、制备组、物料批号和形状，用于采齐后的实际盲测。

**如何理解评审 M3。** 假设空白线偏振度是 0.75，样品也是 0.75，二者偏振方向相同。此时样品的相对平行偏振为 0.75/0.75 = 1，表示它保留了空白的偏振。旋转到空白参考轴后，垂直分量为 0。仿真和实验都这样算。前、后任一次空白偏振太弱，或两次方向相消使平均参考偏振太弱，归一化偏振填 NaN。通过强度质控的透射通道仍可报告。

**两种空白统计怎样测。** 例如同一束光跨日从 100 变为 110，两天独立放在样品位的纯水也分别读 100、110。参考亮度改变了 10%，两次归一化的透射率都等于 1。实际操作时保留前空白与后空白，并在中间像放样品一样重新放入一份独立纯水，三组分别拍摄。换天重复，按相同波长和配置计算处理后读数的标准差。归约输出 `blank_variation.csv`（样品位空白）和 `reference_drift.csv`（照明参考漂移）；只有实测了匹配空白且标准差有效的波长可报告带噪声权重的结果。空白挡光后的净强度理论值为零，无法用空白的净 Q/I 估计真实颗粒保偏率的重复性，后者另采匹配样品重复。


