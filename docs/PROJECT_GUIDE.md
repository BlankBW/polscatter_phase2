# 工程逻辑与文件导读

这个工程研究小角散射条件下的三类悬浮颗粒分类。仿真先计算相机接收范围内的光，再用透射、散射和偏振特征比较不同输入。历史球形基线和新的带噪非球形实验各自保存。实测入口从原始 TIFF 提取对应的参考校正量，**三类实际样品的分类性能待测**。[阶段状态](../STATE.md)

## 1. 数据处理流程

本页原有 A/B/C/D 说明描述历史球形数据。阶段 2S 的形状、带噪环带、连续谱和新版归约见[形状仿真导读](SHAPES.md)。新生成的直射数据用空白参考方向归一偏振，参考光漂移另表记录。

```mermaid
flowchart TD
    A["设计参数和物性数据"] --> B["simulate：计算悬液光谱"]
    C["采集清单、相机配置、原始 TIFF"] --> D["reduce：扣暗、质控、提取特征"]
    B --> S["仿真 spectra.npz"]
    D --> R["实测 spectra.npz 与空白统计"]
    S --> E["classify：训练并评估 A/B/C/D"]
    E --> M["模型 NPZ、指标与逐样品预测"]
    M --> P["predict：加载模型逐条打分"]
    S --> P
    S --> T["transfer：比较三种训练来源"]
    R --> T
    M --> F["plot：从已有 CSV 重画图表"]
```

[phase2.py](../phase2.py) 是命令行入口。`main()` 解析子命令和参数，再调用相应模块。`new_run()` 先写临时目录，成功后才改名成目标目录，已有输出目录会被拒绝。平时读代码可以从这里跳到具体函数，命令示例集中在[运行说明](RUNNING.md)。

### 共同的数据格式

仿真和实测都用 [data.py](../polscatter/data.py) 读写数据集。NPZ 是把若干 NumPy 数组放进一个文件的容器。数据集 `spectra.npz` 与模型 `C20.npz` 都是 NPZ，但保存的内容不同。

| 数据集字段 | 意义 |
|---|---|
| `X` | 三维数组，顺序是 **样品 × 波长 × 通道**，通道固定为 `Tapp, q, u`。`X[i,j,1]` 是第 `i` 条样品响应在第 `j` 个波长上的 `q`。 |
| `nm` | 一维波长网格，单位 nm，严格递增。 |
| `sample`、`group` | 唯一的样品记录号，以及其母场景或制备分组号。一份独立制备的比色皿悬液是一条实测样品记录，连续帧属于重复观测。 |
| `label`、`day`、`domain` | 类别、日期和来源。三分类用 `algae`、`quartz`、`PS`；空白与对照可另标。仿真的 `day` 为 `simulation`，实测填实际采集日期。 |

`Tapp` 表示有限接收范围内的表观透射率，`q=Q/I`、`u=U/I` 表示归一化线偏振分量。缺测或未通过质控的波长可以在数据集中保留为 NaN，进入模型的特征必须有效。分类展平特征时，按**先通道、再波长**排列。例如 B 的一行先放 401 个 `Tapp`，再放 401 个 `q`，最后放 401 个 `u`。

## 2. 光学仿真用了什么模型

主要代码在 [physics.py](../polscatter/physics.py)。从 `indices()`、`kernel()`、`observe()`、`simulate()` 四个函数读起。

| 步骤 | 代码做什么 | 为什么这样做 |
|---|---|---|
| `indices()` 建立物性 | 计算介质和颗粒的波长相关折射率。水默认用 20 °C 蒸馏水曲线，也支持有来源记录的透明介质表。PS 使用分波段的复折射率，结晶石英粉采用普通光折射率的标量近似，微藻采用 EAP 藻群光谱构造双层球，SiO₂ 对照采用熔融石英代理。 | 散射取决于粒径和颗粒相对介质的复折射率。区分物性来源和有效波段，才能追溯每段结果。 |
| `kernel()` 求单粒子散射 | 用 `scattnlay` 求均匀球或双层球的散射振幅。大粒径均匀球走 `miepython`。由两个振幅得到 Mueller 矩阵的相关元素，围绕光轴对圆形接收锥积分，得到消光截面、总散射截面、收集强度截面和线偏振保留截面。 | 球模型能在统一的波长与粒径网格上计算可比的强度和偏振响应。接收角有限，散射出射的光只有一部分进入相机。 |
| `observe()` 算悬液的接收总光 | 设面数密度为 `N`，粒径平均后的消光、收集强度和线偏振保留截面为 `Cext`、`CI`、`CL`。直射衰减为 `exp(-N·Cext)`，表观透射率为 `exp(-N·Cext)·(1+N·CI)`。入射的 `q,u` 分别乘以 `(1+N·CL)/(1+N·CI)` 得到归一化输出。 | 当前相机轴上保留直射光。模型在小角、稀悬液近似下，把直射和一次散射合成相机口径内的响应。 |
| `simulate()` 生成悬液仿真数据 | 对每种材料，先计算各粒径的单颗粒光学截面。再按母场景中各粒径的颗粒数占比，对这些截面加权平均。最后把平均截面与各档颗粒面数密度代入 `observe()`，得到对应的悬液接收光谱 `Tapp、q、u`。 | 在材料和粒径分布固定时，改变浓度只需调整颗粒面数密度，即可复用平均截面。角分辨文件记录单颗粒在不同散射角的 `I、Q、U`。悬液光谱文件记录相机接收到的直射光和接收锥内散射光合成后的响应，用于分类。 |

### 偏振和退偏在代码里在哪里

默认水平线偏振入射 `q_in=1, u_in=0`，水中接收半角为 2°。`observe()` 中的保留系数让总光的 `q` 略低于 1，圆形接收几何下 `u` 恒为零。可从 `q,u` 计算线偏振度 `DoLP=sqrt(q²+u²)`；当前设置的线偏振度下降量是 `1-DoLP`。若退偏比定义为相对于入射方向的交叉/平行强度比，则为 `(1-q)/(1+q)`。这两种量可由保存的通道派生，当前分类直接使用 `q,u`。

现有 400–800 nm 仿真的总光 `q` 变化量约为 9×10⁻⁶。`angular_spectra.npz` 另存方位角为零的角分辨散射 `I,Q,U`，`+Q` 按散射平面定义。使用这份结果计算散射光的偏振比时，应按它的参考轴和散射角解读。球形代理、圆形接收锥和单次散射都是模型假设，多次散射、真实粒子形貌、仪器噪声和跨日漂移的影响待实测。[公式与物性依据](SOURCES.md) · [正式光谱目录](../results/simulation/)

## 3. 仿真数据怎么建，为什么这样建

1. **建网格。** 默认 350–800 nm、1 nm 步长，共 451 点。分类前求三类共同有效波段。藻群物性代理从 400 nm 起有效，这次分类用了 400–800 nm 的 401 点。
2. **建母场景。** 用固定种子生成 24 组粒径分布参数。每组抽取数分布中心参数 5–10 µm 和宽度参数 0.7–1.7 µm，在 3–12 µm 的整数粒径格上按截断高斯形状归一化权重。同一组的微藻、石英和 PS 共用这套粒径权重，以降低“某一类别总是更大”带来的混杂。微藻类别的三个藻群代理按母场景顺序轮换。
3. **每类做三档浓度。** 每一档在 525 nm 的目标消光光学厚度为 0.02、0.05 或 0.08。用目标厚度除以该材料在 525 nm 的粒径平均消光截面，反推出面数密度。这样可在同档对齐参考波长的消光强度尺度，各材料对应的颗粒数可以不同。代码同时检查全谱光学厚度不超过设计上限 0.2。
4. **保存事件和分组。** 共有 24 × 3 × 3 = **216 条响应**，`X.shape = (216, 451, 3)`。一组九条响应共享粒径设计，后续划分时整体进入一个集合。实验已有的 1、10、500 µm SiO₂ 球单独计算为无机对照。

这些粒径和浓度是受控仿真的设计参数。固定参考条件让材料和光路的影响更容易解读，也限制了这个算例可以代表的实际颗粒分布。[设计配置](../config/study.json) · [运行参数快照](../results/simulation/design.json) · [样品参数表](../results/simulation/scenarios.csv)

## 4. 分类、压缩和预测为什么这样设计

[evaluate.py](../polscatter/evaluate.py) 的 `classify()` 使用 **StandardScaler（标准化）→ 可选 PCA（主成分分析）→ LinearSVC（线性支持向量机）**。标准化按训练数据拟合各列的均值与尺度，使不同量级的通道可以一起进入模型。线性 SVM 是这组消融实验的统一基线，也便于比较模型开销。PCA 是线性投影，既可测特征压缩，也可用逆变换计算物理通道的重建误差。

| 方案 | 实际输入与处理 | 想回答的问题 | 本次留出宏 F1 |
|---|---|---|---:|
| A | 连续谱 `Tapp`，401 维 | 仅靠透射谱，三类能分到什么程度？ | 0.911 |
| B | 连续谱 `Tapp/q/u`，1,203 维 | 加入线偏振后，留出分类怎样变化？ | 1.000 |
| C2／C5／C10／C20 | 在 B 上做 PCA，分别保留 2、5、10、20 项 | 减少特征载荷后，分类与重建分别损失多少？ | 所选 C20 为 1.000 |
| D | 450、525、680 nm，各三个通道，共 9 维 | 连续谱收窄到几个候选激光波长，仿真中还剩多少分类能力？ | 0.956 |

**怎样避免把相似的样品同时放进训练与测试？** `partition()` 用母场景分组，默认这次是 19 组训练（171 条）、5 组留出（45 条，每类 15 条）。再在训练组内做四折交叉验证。标准化、PCA 和 SVM 均在每个训练折内拟合。`tune()` 比较 `C = 0.01, 0.1, 1, 10`，按训练交叉验证宏 F1 选参数。所报告的 PCA 维数也按训练交叉验证成绩选出，同分时取较小维数。宏 F1 是各类 F1 的等权平均，另用召回率和混淆矩阵查看各类错在哪里。

**压缩后的 80 B 具体是什么？** C20 的每条样品用 20 个 float32 系数，20 × 4 B = 80 B。投影和分类仍需在某处计算，模型文件大小和桌面推理耗时单独记录。若只需类别，[benchmark.py](../polscatter/benchmark.py) 可把标准化、PCA 和 SVM 合成一次线性打分加偏置，直接接收完整特征。若要传输主成分或恢复光谱，仍要用显式 PCA 路径。桌面计时仅覆盖从已备特征到类别的计算。

**怎么从模型文件得出一条预测？** [deploy.py](../polscatter/deploy.py) 按模型记录的波长和通道顺序取数据，展平后由 `benchmark.scores()` 计算每类线性 SVM 分数，取最大者。分数是决策值，可正可负。显式 PCA 模型另外保存 float32 主成分及其重建谱。`predict` 对输入文件里的所有样品运行；若给整个仿真集，输出 216 条。`classify` 导出的逐样品留出预测和性能仅针对 45 条留出响应。[分类指标](../results/classification/metrics.csv) · [开题结果与图注](SUMMARY_2C.md)

### 顺着一条样品追代码

以 `design-000-algae-0.02` 为例。先在[场景表](../results/simulation/scenarios.csv)找到母场景 `design-000`、藻群代理和 525 nm 消光光学厚度 0.02。再在[划分表](../results/classification/split.csv)确认它是留出样品，到[分类预测表](../results/classification/predictions.csv)筛选这个样品和 `C20`，最后在[已保存模型的预测输出](../results/predict_check_r01/predictions.csv)看三类决策分数。这个例子的微藻分数最高，预测标签为 `algae`。

## 5. 实测 TIFF 怎么接入，下一阶段测什么

- **先建批和复测。** [prepare_2d.py](../prepare_2d.py) 建立空目录和采集清单，日期和设置编号由实采填写。[check_retest.py](../check_retest.py) 从同设置暗场及首次 0°、22.5°、回零 0° 三组 TIFF 提取平均 Stokes。它按记录的旋向计算角差，检查外 ROI 零触顶及两项角度误差均在 ±3° 内，并报告回零强度和 DoLP 变化。2D 先用这条路径验证实际光路。
- **取样品级特征。** [imaging.py](../polscatter/imaging.py) 的 `stokes_frame()` 在外 ROI 检查原始像素触顶，在对齐到 2×2 偏振单元的内 ROI 取四相位均值并按配置修正增益。从四个分析方向得到 `I=(I0+I45+I90+I135)/2`、`Q=I0-I90`、`U=I45-I135`。`reduce_measurements()` 再用同设置暗场扣除偏置，令 `Tapp` 等于样品强度除以前后匹配空白的平均强度，`q,u` 各用样品自身强度归一化。触顶、暗场不足或弱信号会留下质控状态，该样品在对应波长的模型特征标为 NaN。
- **估算跨日波动。** 用通过质控的前后空白计算每天的参考值，再按波长求日均值之间的样本标准差。至少要有两个有效日期。`Tapp_sd` 是参考强度标准差除以平均参考强度；`q_sd`、`u_sd` 对应归一化偏振分量。实际光路或介质变化时分开建清单统计，`settings_id` 供追溯。跨日空白可帮助判断仿真中很小的偏振差异是否可测。
- **等三类实测数据齐备后比较迁移。** `transfer()` 用仿真和实测共有的激光波长，评估纯仿真训练、纯实测训练、仿真＋实测联合训练。联合训练按数据域平衡类权重，并在实测训练组内选仿真权重。三种方案统一用事先留出的实测日期评估，训练中也剔除与留出样品共享制备批次的记录。现在该链路已有合成夹具测试，现场新增 TIFF 和三类盲测均待采集。[运行说明和采集步骤](RUNNING.md)

## 6. 目录和文件索引

### 工程根目录与模块

| 位置 | 具体作用 |
|---|---|
| [README.md](../README.md) · [AGENTS.md](../AGENTS.md) · [STATE.md](../STATE.md) | 首页导航、研究交接规则、阶段状态与恢复入口。归入根目录方便进入项目时定位。 |
| [requirements.txt](../requirements.txt) · [.gitignore](../.gitignore) | 固定 Python 依赖版本、定义版本管理需忽略的本地环境和缓存。 |
| [phase2.py](../phase2.py) | 主入口，提供 `simulate`、`classify`、`predict`、`plot`、`reduce`、`transfer`，并统一保护输出目录。 |
| [check_physics.py](../check_physics.py) | 检验角积分、光谱网格的数值收敛；可回放阶段一原始 TIFF 并与历史汇总核对。 |
| [prepare_2d.py](../prepare_2d.py) · [check_retest.py](../check_retest.py) | 前者创建 2D 实采空批次，后者检查 525 nm 三角度复测。 |
| [polscatter/\_\_init\_\_.py](../polscatter/__init__.py) · [polscatter/data.py](../polscatter/data.py) | 标识 Python 包；`data.py` 集中定义标签、通道、配置读取、NPZ 格式校验和激光波长选择。 |
| [polscatter/physics.py](../polscatter/physics.py) · [polscatter/imaging.py](../polscatter/imaging.py) | 仿真正演与实测归约，对应两条数据路径。 |
| [polscatter/evaluate.py](../polscatter/evaluate.py) · [polscatter/benchmark.py](../polscatter/benchmark.py) | 前者负责切分、训练、选模和迁移评估；后者导出系数、计算分数和测量部署开销。 |
| [polscatter/deploy.py](../polscatter/deploy.py) · [polscatter/figures.py](../polscatter/figures.py) | 加载已保存模型做预测；基于表格画四类诊断图。 |
| [tests/test_pipeline.py](../tests/test_pipeline.py) · [tests/test_2d_preparation.py](../tests/test_2d_preparation.py) | 前者验证光学极限、相机归约、仿射模型等价和跨日划分；后者用临时合成 TIFF 从命令行验证 2D 的建批、角度质控和跨日统计。 |
| [docs/](./) | 本导读解释工程结构，[RUNNING.md](RUNNING.md) 提供可执行命令，[SOURCES.md](SOURCES.md) 追溯物性、公式和依赖来源，[SUMMARY_2C.md](SUMMARY_2C.md) 汇总开题可用的仿真指标及图注。 |

### 输入、实验模板与本机目录

| 位置 | 具体作用 |
|---|---|
| [config/study.json](../config/study.json) | 仿真波段、介质、光路、粒径和母场景参数。 |
| [config/lasers.csv](../config/lasers.csv) | 激光线的标称值、实测中心波长、启用与标定状态。450、680 nm 当前为计划项；清单中的启用值也用于仿真候选线。 |
| [config/camera.json](../config/camera.json) | 四相位映射、内外 ROI、增益、触顶阈值与逐波长覆盖参数。默认取阶段一参考值，各波长增益待实标。 |
| [config/acquisition.csv](../config/acquisition.csv) | 实测清单的空表头。每行绑定一个样品和波长及四组 TIFF 的匹配路径。 |
| [data/galpin_S1_uv.csv](../data/galpin_S1_uv.csv) · [data/zhang_ps.csv](../data/zhang_ps.csv) | PS 的公开物性表。前者用于近紫外 `n,k`，后者提供可见波段的 `k`。 |
| [data/eap/501nm_extended_e1701000.mat](../data/eap/501nm_extended_e1701000.mat) · [EAP_invivo_means.csv](../data/eap/EAP_invivo_means.csv) · [LICENSE](../data/eap/LICENSE) | EAP 胞质折射率相关数组、各藻群的体内吸收光谱及随附许可。用来构造双层球代理。 |
| [templates/phase2d_525/](../templates/phase2d_525/) | 两日、单条 525 nm 候选线的示例空批次。`acquisition.csv` 提供行和路径，`camera_reference.json` 提供历史配置参考。`angles/` 存试拍、暗场和三个角度；`blanks/day_*/line_*/` 含暗场、前空白、样品位空白和后空白目录。`.gitkeep` 让空目录随版本保留。 |
| [output/pdf/phase2d_bench_record.pdf](../output/pdf/phase2d_bench_record.pdf) | 三页可打印记录单，分别记录仪器与光路、525 nm 检验、匹配空白及跨日汇总。 |
| [.cache/2d_preprint/build.py](../.cache/2d_preprint/build.py) · [.cache/simulation-initial/](../.cache/simulation-initial/) · [.cache/classification-initial/](../.cache/classification-initial/) | PDF 生成源码及早期研究输出。早期文件的用途与正式结果中同名文件相同，用于追溯。 |
| `.cache/mpl/`、`.cache/numba/`、`.cache/python/`、`.cache/uv/` | 本机绘图、数值编译和 Python 环境安装缓存。`.cache/2d_preprint/` 的 PNG 是本地审图预览。 |
| `.venv/`、`__pycache__/`、`.git/` | 本机 Python 虚拟环境、Python 可重建字节码、Git 本地版本历史。 |
| `acquisitions/` | 正式实验建批时才创建。按实际配置保存原始图像、记录、相机配置和批次输出，目录示例见[运行说明](RUNNING.md)。阶段一原始 TIFF 保存在本工作区以外。 |

### 正式结果与历史回放

| 目录或文件 | 读它可以得到什么 |
|---|---|
| [results/simulation/spectra.npz](../results/simulation/spectra.npz) | 默认的 216 条仿真悬液响应，分类和预测的输入。 |
| [design.json](../results/simulation/design.json) · [scenarios.csv](../results/simulation/scenarios.csv) | 本次运行的设计参数快照及逐样品的粒径分布、材料、光学厚度与面数密度。 |
| [optical_constants.csv](../results/simulation/optical_constants.csv) · [silica_controls.csv](../results/simulation/silica_controls.csv) | 各层的绝对 `n,k` 与介质折射率；SiO₂ 对照各粒径和波长的四种截面。 |
| [angular_spectra.npz](../results/simulation/angular_spectra.npz) · [angular_at_lasers.csv](../results/simulation/angular_at_lasers.csv) | 全波段各材料的粒径×波长×散射角×Stokes 输出；CSV 摘出候选线和代表粒径或对照粒径。 |
| [results/classification/](../results/classification/) 下 `A.npz`、`B.npz`、`D.npz`、`C2.npz`、`C5.npz`、`C10.npz`、`C20.npz` | 逐方案保存特征规格和模型系数，供 `predict` 直接加载。`C*_fused.npz` 保存对应的合并系数，仅用于从全维特征直接打分。 |
| [metrics.csv](../results/classification/metrics.csv) · [confusion.csv](../results/classification/confusion.csv) · [predictions.csv](../results/classification/predictions.csv) | 分数、召回率与开销；各真实／预测类别组合的计数；按模型和样品编号保存的逐条留出标签。 |
| [split.csv](../results/classification/split.csv) · [run.json](../results/classification/run.json) · [reconstruction.csv](../results/classification/reconstruction.csv) | 每条响应所属分区；源数据、种子、激光、内层折与 PCA 选择记录；逐 PCA 维数、波长及通道的重建 RMSE 和可用的空白噪声对照。 |
| [results/classification/](../results/classification/)、[results/figures_2c_r01/](../results/figures_2c_r01/) 和 [results/figures_2c_r02/](../results/figures_2c_r02/) 下的四幅 PNG | `pca_tradeoff.png` 比较维数与 F1、重建误差；`reconstruction_spectrum.png` 展开逐波长误差；`deployment_tradeoff.png` 比较训练组成绩、桌面时延和特征载荷；`confusion.png` 展示留出结果。`r01` 为 2C 首轮刷新，`r02` 为开题小结采用的定稿。 |
| [results/predict_check_r01/](../results/predict_check_r01/) 和本地 `results/learn_predict_*/` | 已保存模型验证及练习运行。`predictions.csv` 为每类分数和预测，`scores_float32.npy` 为主成分，`reconstructed.npz` 为回到物理量后的光谱。 |
| [results/validation/numerical_convergence.csv](../results/validation/numerical_convergence.csv) · [phase1_replay.csv](../results/validation/phase1_replay.csv) | 前者核查角积分和波长插值，后者核查阶段一六个角度组从旧原始 TIFF 回放的 Stokes、触顶和角度。 |
| [results/phase1_retest_replay_r01/angles.csv](../results/phase1_retest_replay_r01/angles.csv) · [qc.json](../results/phase1_retest_replay_r01/qc.json) | 用新三角度入口回放 12 月 1 日旧光路的逐组误差与质控。保存批次来源、暗场、旋向、回零偏差及是否通过两项联合判据。 |

2D 新批次将由 `reduce` 输出 `measurements.csv`（按样品和波长核对 Stokes、特征、质控和前后空白变化）、`spectra.npz`（样品级模型输入）和 `blank_variation.csv`（按波长记录有效日期数与跨日波动）。后续 `transfer` 会输出三种训练来源的模型、指标、混淆矩阵、逐条预测以及记录训练和盲测样品的 `transfer.json`。
