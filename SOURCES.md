# 数据、公式与复现依据

默认算例在透明介质、稀悬液、圆形均匀接收锥中计算单次弹性散射。表内的每个代理均有适用条件。对实验定量拟合时，替换为实验批次、实际介质与接收几何。所有长度在进入散射求解器前统一为 µm，报表波长用 nm，散射角为水中角。

| 代码位置或输入 | 数值和公式 | 原始依据 |
|---|---|---|
| `physics.water` | 20 °C 蒸馏水实折射率，Sellmeier 形式，波长以 µm 代入。可切换为自带源说明的实测介质表。 | [Daimon–Masumura](https://doi.org/10.1364/AO.46.003811) · [CC0 系数表](https://github.com/polyanskiy/refractiveindex.info-database/blob/master/database/data/main/H2O/nk/Daimon-20.0C.yml) |
| `indices / SiO2_control` | Malitson 熔融石英色散，透明实心均匀球参考。用户确认的是 SiO₂ 成分，实物的孔隙、晶型仍应按货号匹配。1、10、500 µm 是用户给出的标称直径。 | [Malitson](https://doi.org/10.1364/JOSA.55.001205) · [系数及适用范围](https://github.com/polyanskiy/refractiveindex.info-database/blob/master/database/data/main/SiO2/nk/Malitson.yml) |
| `indices / quartz` | Ghosh 室温普通光折射率，用作透明、各向同性等体积球的标量近似。矿粉棱角、双折射、取向、絮团及孔隙会产生模型误差。 | [Ghosh](https://doi.org/10.1016/S0030-4018(99)00091-7) · [系数表](https://github.com/polyanskiy/refractiveindex.info-database/blob/master/database/data/main/SiO2/nk/Ghosh-o.yml) · [不规则水中颗粒实测](https://misclab.umeoce.maine.edu/ftp/classes/OO2017/readings/Slade_LISST-VSF_IEEE_2013.pdf) |
| `indices / PS`，350 至不足 400 nm | `data/galpin_S1_uv.csv` 是 Galpin 等 2017 补充表 S1 的 347–421 nm 摘录。按原表记录 n、k 及不确定度并在表内线性插值。气溶胶乳胶球与水悬液批次存在差异，部分 k 的不确定度大于其中心值。 | [论文](https://doi.org/10.1080/02786826.2017.1339014) · [CC BY 4.0 补充材料](https://doi.org/10.6084/m9.figshare.5099032)，文件 8649007，原始 DOCX MD5 `30535832d2c1437642a207ad8969c53b` |
| `indices / PS`，400–800 nm | 实部使用 Ma 等式 (6)，n=1.5725+0.0031080/λ²+0.00034779/λ⁴，λ 用 µm。论文测量 370–1610 nm，式 (6) 拟合 390–1310 nm。虚部使用 `data/zhang_ps.csv` 的 k 列，来自 Zhang 等 400–800 nm 聚合物表，作为体材料代理。可用保留的两表在 400–420 nm 评估拼接差异。 | [Ma 等](https://doi.org/10.1088/0031-9155/48/24/013) · [Zhang 等](https://doi.org/10.1364/AO.383831) · [CC0 数值表](https://github.com/polyanskiy/refractiveindex.info-database/blob/master/database/data/organic/%28C8H8%29n%20-%20polystyrene/nk/Zhang.yml) |
| `indices / algal_groups` | 读取 EAP 的藻群色素光谱与胞质输入。沿用 notebook 的外壳体积分数 0.2、细胞内叶绿素浓度参数 2e6、675 nm 归一化、0.027 系数及 1.334 参考介质。按作者双层思想对各组应用 1.02、1.10 基准及 Hilbert 色散项。实现使用 SciPy Hilbert，在固定 400–900 nm 网格上计算后取子集；属于源模型的再参数化，未逐点复现其 Fortran 解。输出标注藻群；不能据此为三个实验藻株赋种级标签。 | [EAP 数据论文](https://doi.org/10.1038/s41597-023-02310-z) · [固定提交及 notebook](https://github.com/lisllain/EAP-model/tree/7d3219ef0fffa80528d9df88a57180066b1119d8) · [SciPy Hilbert](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.hilbert.html) |
| `kernel` | x=π n_medium d/λ₀，m=n_particle/n_medium。Scattnlay 以 n+ik 表示吸收，miepython 用 n−ik。计算 Riccati–Bessel 多层球解的 S₁、S₂、Qext、Qsca。大尺寸均匀球用 miepython 的 Wiscombe 振幅；测试与单层 Scattnlay 的截面和两层均质极限对照。 | [Peña–Pal 原始算法](https://doi.org/10.1016/j.cpc.2009.07.010) · [Scattnlay](https://github.com/ovidiopr/scattnlay) · [miepython 归一化](https://miepython.readthedocs.io/en/latest/03a_normalization.html) |
| `kernel / observe` | 取 +Q 平行于散射面。令介质波数 K=2πn/λ₀，则 F11=(abs(S₁)²+abs(S₂)²)/(2K²)，F12=(abs(S₂)²−abs(S₁)²)/(2K²)，F33=Re(S₁S₂*)/K²。方位为零的散射输出为 I=F11+q F12，Q=F12+q F11，U=u F33。旋回共同参考轴后对完整圆孔径作方位平均，I 的核为 F11，线偏振保留核为 (F11+F33)/2。用 2π sinθ dθ 及 Gauss–Legendre 求积积分。 | [散射矩阵与参考面旋转](https://ioccg.org/wp-content/uploads/2022/01/mobley-oceanicopticsbook.pdf) · [miepython 算法](https://miepython.readthedocs.io/en/latest/07_algorithm.html) |
| `observe` | 本项目由矢量单次散射近似推得。面数密度 N 与截面单位互逆，τ=N Cext；小角、进出路径近似等长，Tapp=exp(−τ)(1+N CI)，Qout=exp(−τ)qin(1+N CL)，U 同理，最后除以 Tapp。各粒径按**数量**权重合成截面。忽略路径长度差、多次散射、相干散斑、荧光和器壁鬼像；不把前向振幅当成可再次加入的直射光。 | [矢量传输推导](https://doi.org/10.1016/j.jqsrt.2006.02.065) · [有限接收角的实验效应](https://misclab.umeoce.maine.edu/documents/Bossetal2009.pdf) |
| `imaging` | 偶数 ROI 内的 2×2 马赛克位置按配置映射。I=(I₀+I₄₅+I₉₀+I₁₃₅)/2，Q=I₀−I₉₀，U=I₄₅−I₁₃₅。线性求和与浮点扣暗可交换；偏振比值在扣暗后计算。DoLP=√(q²+u²)，AoLP=atan2(u,q)/2 模 180°。增益为单位值时使用理想分析器基线。 | [四通道偏振相机标定研究](https://amt.copernicus.org/articles/17/1419/2024/) · [polanalyser](https://github.com/elerac/polanalyser) · 实验室 Phase1 v01 的 `config_used.json`、`summary.csv` |
| `evaluate / benchmark / deploy` | StandardScaler → 可选 PCA → LinearSVC。若 P 为 PCA 投影、μp 为 PCA 均值、z=(x−μ)/s，则得分 W[P(z−μp)]+b；合并成 Wraw x+braw。两种实现逐样品核对分数和标签。三分类且采用一对其余时，稠密乘加数为 dC 或 dk+kC。 | [PCA](https://scikit-learn.org/stable/modules/generated/sklearn.decomposition.PCA.html) · [LinearSVC](https://scikit-learn.org/stable/modules/generated/sklearn.svm.LinearSVC.html) · [分组交叉验证](https://scikit-learn.org/stable/modules/generated/sklearn.model_selection.StratifiedGroupKFold.html) |

## 文件溯源

`data/eap` 的原始文件随仓库公开的 GPL-3.0 许可一并保存，均来自上述固定提交。SHA-256 为

```text
50638c22d4596c38da5f34e10d846188faa225d6fb262409f858fce6e9725c02  501nm_extended_e1701000.mat
92051b77cec90744294536dbfe611b65350532b98d7d0f8c32545bb5e4f273a8  EAP_invivo_means.csv
```

`study.json` 的粒径分箱、分布宽度、光学厚度、接收半角、入射偏振和母场景数是实验设计变量。默认合成物性谱配合同一粒径设计探索可分性。每个母场景同时生成三类和三个浓度，固定参考波长处的消光光学厚度以控制浓度混杂。数据中没有声称测得的物种折射率、海水样品浓度、激光谱线宽度或相机接收角。原论文中的编码膜依波矢对入射光场编码，本文的接收锥是样品侧几何参数。[编码膜原文](https://doi.org/10.1038/s41586-024-07398-w) · [编码器作者仓库](https://github.com/WeianHuang23/Dispersion-assisted_High-dimensional_Photodetector)
