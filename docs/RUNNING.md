# 阶段二中文运行说明

形状配对、挡光环带、噪声训练和对应的原始 TIFF 清单见[形状仿真与同口径采集](SHAPES.md)。

## 在本机复核 2C

打开 PowerShell，切到工程根目录。本机使用 Python 3.12.13，依赖版本见 [requirements.txt](../requirements.txt)。

```powershell
Set-Location 'D:\Desktop\polscatter_phase2'
$py = '.\.venv\Scripts\python.exe'
& $py --version
& $py phase2.py --help
& $py -m unittest discover -s tests -v
```

每次运行都指定一个尚未创建的输出目录。程序成功后打印目录的绝对路径。下面使用下一次运行可用的编号，重跑时递增编号。

### 从分类结果重画四张图

```powershell
& $py phase2.py plot results/classification --out results/figures_2c_r03
```

`plot` 从同一分类目录读取 `metrics.csv`、`confusion.csv`、`reconstruction.csv`，并按 `run.json` 的 `selected_pca` 选择重建曲线。该命令复用已记录的分数和延迟，适合排版或更新图注。本轮定稿见[开题小结及四幅图](SUMMARY_2C.md)。

### 加载已保存的 C20 模型

```powershell
& $py phase2.py predict results/classification/C20.npz results/simulation/spectra.npz --out results/predict_check_r02
```

第一个输入是显式 PCA 模型，包含训练时的标准化参数、投影、分类系数、波长和通道。第二个输入采用项目的 NPZ 格式，含 `X`（样品 × 波长 × 通道）、`nm`、`sample`、`group`、`day`、`label`、`domain`。通道顺序为 Tapp、q、u。C20 需要 400–800 nm 的 401 个波长；三条激光线的完整测量可供相应的 D 模型使用。实测输入须匹配模型波长且选中值有限。

| C20 输出 | 本轮可核对的内容 |
|---|---|
| [predictions.csv](../results/predict_check_r01/predictions.csv) | 每个输入样品一行，含类别和三类 SVM 决策分数，最大分数对应预测类别。共 216 行数据。 |
| [scores_float32.npy](../results/predict_check_r01/scores_float32.npy) | 按输入样品顺序保存 216 × 20 个 float32 主成分系数，每行 80 B。 |
| [reconstructed.npz](../results/predict_check_r01/reconstructed.npz) | 从上述系数逆变换的物理量。数组 `X` 为 216 × 401 × 3，附样品编号、波长、通道。 |

下列 PowerShell 命令复核刚生成的预测。两份 CSV 的行数不同，应按样品编号比较。预期为 216 条全量输出、45 条 C20 留出记录、0 条差异。

```powershell
$actual = Import-Csv results/predict_check_r02/predictions.csv
$lookup = @{}
foreach ($row in $actual) { $lookup.Add($row.sample, $row.predicted) }
$reference = @(Import-Csv results/classification/predictions.csv | Where-Object model -eq 'C20')
$diff = @($reference | Where-Object { $lookup[$_.sample] -ne $_.predicted })
[pscustomobject]@{ Total = $actual.Count; HeldOut = $reference.Count; Mismatches = $diff.Count }
```

### 从设计参数重新生成仿真和分类

需要改变物性、接收几何或重新训练时，按下列顺序运行。后一步读取前一步的新结果。

```powershell
& $py phase2.py simulate --design config/study.json --lasers config/lasers.csv --out results/simulation_r02
& $py phase2.py classify results/simulation_r02/spectra.npz --lasers config/lasers.csv --out results/classification_r02
```

在仿真目录核对 `design.json` 和 `scenarios.csv`，分别记录设计参数和各样品的母场景、类别及光学厚度。在分类目录核对 `split.csv` 的训练/留出划分，查 `run.json` 的内层折和所选 PCA，查 `metrics.csv` 的各类召回率、宏 F1 和本次桌面计时。分类会同时保存模型和图表。各次运行的计时可能变化，本次开题小结引用 2B 原始计时。[参数与物性依据](SOURCES.md)

## 2D　重新对光后的基线

### 上台前准备

打印[三页现场记录单](../output/pdf/phase2d_bench_record.pdf)。第 1 页按光路配置填写，第 2 页按 525 nm 复测批次填写，第 3 页按实际日期、每条启用激光各填一张。[525 nm 空清单](../templates/phase2d_525/acquisition.csv)展示两次采集的目录安排。其中的 525 是计划波长，日期和设置编号留待现场填写。

在工程根目录的 PowerShell 中建批。下面以一条 525 nm 激光为例。将批次名换成实际配置编号和序号，`--lines` 后按现场启用情况填一个或多个波长（nm），按输入顺序对应 `line_01`、`line_02` 等目录。建批命令使用新的输出路径。

```powershell
$py = '.\.venv\Scripts\python.exe'
$batch = 'acquisitions/setup01_R01'
& $py prepare_2d.py --out $batch --lines 525
```

| 新批次内的位置 | 现场操作 |
|---|---|
| `camera_reference.json` | 参考阶段一的旧参数。结合本批试拍核实 ROI、相位映射、触顶 DN 和通道增益状态，另存本批 `camera.json`。有逐波长参数时填入 `wavelength_overrides`。 |
| `angles/pilot/`、`angles/dark/`、`angles/raw/` | 分别保存试拍、角度复测的暗场、三个角度组的亮场。 |
| `blanks/day_1/line_01/` 等 | 每次测量分别使用 `dark`、`blank_before`、`sample`、`blank_after` 四个子目录。这里的 `sample` 拍样品位独立空白。 |
| `acquisition.csv` | 已填好相对路径、空白标签和样品编号。把 `day` 填成实际日期（YYYY-MM-DD），把 `settings_id` 填成纸表上对应的配置编号，复核波长。 |

### 固定光路与采集

**给实际光路配置编号，并记录调整日期。** 如果重新对光、移动相机或比色皿、改变接收几何，保留调整前后的记录。每份原始 TIFF、曝光/增益记录、相机配置和采集清单都归入对应批次。若只修正了可追溯的软件参数且保有原始帧，可以另存配置并重新处理历史数据。物理光路改变时，旧帧只能描述调整前的状态。已触顶的像素无法通过重算恢复。

1. **固定新光路。** 登记实际激光、相机朝向、光斑位置、接收几何与曝光/增益。按新试拍确认内外 ROI、像素相位映射及转角正方向。用最亮待测角检查外 ROI 触顶，随后锁定设置。旧批实际曝光读回值为 9995.088 µs、增益为 0 dB，仅作历史记录。[阶段一设置](D:/Desktop/Polarization_Baseline_Kit/Phase1/20261201_R01/settings.csv)
2. **复测 525 nm 无膜、无样品光路。** 沿用阶段一组名与每组至少 20 帧的采集规程。同设置暗场放在新批次的 `dark/`，首次 0°、独立 22.5°、回零 0° 依次放在 `raw/A000_01/`、`raw/A022p5_01/`、`raw/A000_02/`。以首次 0° 为角度参考，检查外 ROI 零触顶和两次折返到 ±90° 范围的相对角误差是否在 ±3° 内，另记录回零强度、DoLP 变化。保留超限组及复测批号。[采集规程](D:/Desktop/Polarization_Baseline_Kit/Phase1/protocol.tex)
3. **建立新配置的跨日空白。** 对每条实际启用激光，固定匹配的比色皿、朝向、介质和采集设置，在至少两个不同日期分别采当日暗场及匹配空白。沿用已有 `reduce` 接口时，可在样品位独立采一组同介质空白，标记 `label=blank`，配独立前、后空白。按同一配置和介质单独建清单运行 `reduce`，因为程序按波长和日期汇总。检查 `measurements.csv` 的质控及 `blank_variation.csv` 的有效天数、相对强度波动和 q、u 标准差。阶段一无池数据单独归档。

### 采后处理

新批次在 `angles/` 下读角度复测原始帧。用现场记录的旋向（1 或 -1）处理，打开 `angles_r01/qc.json` 核对。采齐跨日空白后运行第二条分析命令。若先检查第一天，在同一目录另存只含已采行的清单，另取输出目录名；此时 `days=1`、跨日标准差为 NaN。正式汇总使用完整清单。

```powershell
$rotationSign = Read-Host '输入本批记录的旋向（1 或 -1）'
& $py check_retest.py "$batch/angles" --camera "$batch/camera.json" --rotation-sign $rotationSign --out "$batch/results/angles_r01"
& $py phase2.py reduce "$batch/acquisition.csv" --camera "$batch/camera.json" --out "$batch/results/blanks_r01"
```

先查 `measurements.csv` 每条记录的 `qc`、`polarization_valid` 和 `saturated_pixels`。当前 `blank_variation.csv` 仅使用标签为 blank 的独立样品位空白，按实际启用波长统计最终 Tapp、平行与垂直相对偏振的样本标准差；对应通道需要至少两个有效日期。日均前后参考亮度与偏振分量的波动另列在 `reference_drift.csv`。同一清单须使用匹配的光路、介质和采集设置。

以下是**历史回放**命令，使用 12 月 1 日的配置和旋向。

```powershell
& $py check_retest.py 'D:\Desktop\Polarization_Baseline_Kit\Phase1\20261201_R01' --camera config/camera.json --rotation-sign 1 --out results/phase1_retest_replay_r02
```

输出 `angles.csv` 逐组记录帧数、触顶、Stokes 和相对角误差。`qc.json` 记录暗场统计、配置和两项验收条件的联合结果。旧批回放中，22.5° 误差 +3.551°、触顶 79 次，回零误差 +1.609°、触顶 62 次。新批应独立计算同一组指标。[历史回放](../results/phase1_retest_replay_r01/angles.csv)
