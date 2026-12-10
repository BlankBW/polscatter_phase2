"""Single-scattering predictions. Equations, units and scope are listed in SOURCES.md."""
import csv
import math
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.signal import hilbert
from scipy.special import roots_legendre
from scattnlay import scattnlay

from .data import ROOT, save_dataset, write_rows, write_json


# 按 Sellmeier 色散式计算实折射率，先将 nm 换成 µm，使单位和系数匹配。
def sellmeier(nm, offset, pairs):
    # RI database formula 2: wavelength in micrometres, poles in um².
    w2 = (np.asarray(nm) / 1000)**2
    return np.sqrt(1 + offset + sum(b*w2/(w2-c) for b,c in pairs))


# 返回 20 °C 蒸馏水在各波长的实折射率，系数出处见 docs/SOURCES.md。
def water(nm):
    return sellmeier(nm, 0, [(0.5684027565,0.005101829712), (0.1726177391,0.01821153936),
                             (0.02086189578,0.02620722293), (0.1130748688,10.69792721)])


# 构造介质折射率和各材料相对于介质的复折射率。材料数组的两轴是波长和球体层数。
def indices(nm, cfg):
    if cfg["medium"] == "distilled_water_20C":
        medium = water(nm)
    elif cfg["medium"] == "tabulated":
        if not cfg.get("medium_source"):
            raise ValueError("Document the source, temperature and salinity of the medium RI table.")
        table = np.genfromtxt(cfg["medium_table"],delimiter=",",names=True)
        if (table.size<2 or not np.all(np.diff(table["nm"])>0)
                or not np.isfinite(table["n"]).all() or np.min(table["n"])<=1):
            raise ValueError("Supply increasing nm and real n > 1 for the transparent host.")
        medium = np.interp(nm,table["nm"],table["n"],left=np.nan,right=np.nan)
        if np.any(~np.isfinite(medium)):
            raise ValueError("Limit the design wavelength grid to this medium's measured coverage.")
    else:
        raise ValueError("Choose distilled_water_20C or tabulated medium.")
    # 分别计算 SiO₂ 对照和结晶石英代理；PS 在 400 nm 两侧使用不同来源。
    glass = sellmeier(nm, 0, [(0.6961663,0.0684043**2), (0.4079426,0.1162414**2),
                             (0.8974794,9.896161**2)])
    quartz = sellmeier(nm, 0.28604141, [(1.07044083,0.0100585997),(1.10202242,100)])
    uv = np.genfromtxt(ROOT/"data/galpin_S1_uv.csv", delimiter=",", names=True)
    bulk = np.genfromtxt(ROOT/"data/zhang_ps.csv", delimiter=",", names=True)
    w = nm/1000
    ps = (1.5725 + 0.0031080/w**2 + 0.00034779/w**4).astype(complex)
    ps += 1j*np.interp(nm, bulk["nm"], bulk["k"])
    # Keep different experimental sources explicit. Overlap is exported for audit.
    short = nm < 400
    ps[short] = np.interp(nm[short], uv["nm"], uv["n"]) + 1j*np.interp(nm[short], uv["nm"], uv["k"])
    materials = {"quartz": (quartz/medium)[:,None], "PS": (ps/medium)[:,None],
                 "SiO2_control": (glass/medium)[:,None]}
    # EAP notebook parameters, 675 nm normalization, core and shell baseline indices.
    # Build on a fixed grid before subsetting so RI never depends on the user's spectral window.
    # 藻群代理用固定波长网格生成色散，再取本次仿真的波长。400 nm 以下保留为缺失。
    ref_nm = np.arange(400,901)
    ri = loadmat(ROOT/"data/eap/501nm_extended_e1701000.mat")["RIs"]
    core_k = np.interp(ref_nm, 1000*ri[:,5], ri[:,0])
    core = 1.02 + hilbert(core_k).imag + 1j*core_k
    with (ROOT/"data/eap/EAP_invivo_means.csv").open(encoding="utf-8-sig") as f:
        spectra = list(csv.DictReader(f))
    src_nm = [float(r["wavelength"]) for r in spectra]
    for group in cfg["algal_groups"]:
        shape = np.interp(ref_nm, src_nm, [float(r[group]) for r in spectra])
        shell_k = shape / shape[275] * (675e-9/1.334)*(0.027*2e6/0.2)/(4*np.pi)
        shell = 1.10 + hilbert(shell_k).imag + 1j*shell_k
        # EAP layers are relative to 1.334. scattnlay uses n+i*k for passive material.
        # EAP 的参考介质折射率为 1.334，换算到当前介质；scattnlay 用正虚部表示吸收。
        layers = np.column_stack([np.interp(nm, ref_nm, z, left=np.nan)/medium*1.334 for z in (core,shell)])
        materials[group] = layers
    return medium, materials


# 给定粒径和材料，计算消光、总散射、接收锥内强度和线偏振保留截面，同时输出角分辨 I、Q、U。
def kernel(diameter, nm, medium, layer_m, half_angle, order, theta_plot, q, u):
    """Return (Cext, Csca, collected I, collected linear retention) [um²] and angular I,Q,U [um²/sr]."""
    # Gauss quadrature in theta, so the forward peak is sampled even near the axis.
    waves = 2*np.pi*medium/(nm/1000)
    x = waves*diameter/2
    nquad = max(order, math.ceil(half_angle*x.max())+8)
    # 用 Gauss–Legendre 求积对接收锥内的散射角积分，立体角权重包含 sin(θ)。
    nodes, weights = roots_legendre(nquad)
    theta = (nodes+1)*half_angle/2
    omega = np.pi*half_angle*weights*np.sin(theta)
    angles = np.r_[theta, theta_plot]
    result = np.full((len(nm),4), np.nan)
    angular = np.full((len(nm),len(theta_plot),3), np.nan)
    for i in np.flatnonzero(np.isfinite(layer_m).all(axis=1)):
        # 大颗粒使用 miepython，其他粒径使用可处理多层球的 scattnlay。两库吸收符号约定相反。
        if diameter >= 100:
            import miepython
            m = layer_m[i,0].conjugate()
            qe, qs, _, _ = miepython.efficiencies_mx(m, x[i])
            s1, s2 = miepython.S1_S2(m, x[i], np.cos(angles), norm="wiscombe")
        else:
            sizes = x[i]*np.array([0.8**(1/3),1.0] if layer_m.shape[1]==2 else [1.0])
            _, qe, qs, _, _, _, _, _, s1, s2 = scattnlay(sizes, layer_m[i].astype(complex), angles)
        # 由两个复散射振幅构造 Mueller 矩阵元素。F33 中的共轭乘积保留两振幅的相对相位影响。
        inv_k2 = 1/waves[i]**2
        a, b = np.abs(s1)**2, np.abs(s2)**2
        f11 = (a+b)*0.5*inv_k2
        f12 = (b-a)*0.5*inv_k2
        f33 = np.real(s1*s2.conjugate())*inv_k2
        # Circular acceptance, uniform azimuth and shared paraxial camera axes.
        # Azimuth-averaged Mueller elements: M00=F11, M11=M22=(F11+F33)/2.
        # 圆形接收锥对方位角平均后，强度核为 F11，线偏振保留核为 (F11+F33)/2。
        area = np.pi*(diameter/2)**2
        result[i] = (area*qe, area*qs, omega@f11[:nquad], omega@((f11[:nquad]+f33[:nquad])/2))
        # Directional output at azimuth zero, +Q parallel to scattering plane.
        # 角分辨输出取方位角 0，以散射平面定义 +Q，截面密度单位为 µm²/sr。
        angular[i] = np.column_stack((f11+q*f12, f12+q*f11, u*f33))[nquad:]
    return result, angular


# 将截面和颗粒面数密度换成相机端三个通道。轴上总光由衰减后的直射光和一次散射光组成。
def observe(cross, column, q, u):
    # Direct plus first-scattered light with a common near-forward path.
    # column: particles/um²; Cext, CI and CL: um².
    ext, _, ci, cl = cross.T
    # 面数密度乘以消光截面得到无量纲光学厚度，指数衰减给出直射部分。
    direct = np.exp(-column*ext)
    intensity = direct*(1+column*ci)
    # 归一化之后，直射和散射强度构成分母。默认水平入射时 q 只略微下降，u 保持为零。
    fraction = (1+column*cl)/(1+column*ci)
    return np.column_stack((intensity, q*fraction, u*fraction))


# 从配置生成波长、粒径和母场景，最终写出数据集和散射辅助结果。
def simulate(cfg, out, lasers):
    start, stop, step = cfg["wavelength_nm"]
    if not 350 <= start < stop <= 800 or step <= 0:
        raise ValueError("Built-in source coverage supports a 350–800 nm grid.")
    # 在常规波长网格中补入波段内的激光线及 525 nm 浓度参考点。
    nm = np.unique(np.r_[np.arange(start, stop, step), stop, lasers[(lasers>=start)&(lasers<=stop)],525.])
    if not start <= 525 <= stop:
        raise ValueError("Scenario normalization requires the 525 nm reference.")
    angles = np.deg2rad([0,0.05,0.1,0.25,0.5,1,2,4,8])
    q, u = cfg["incident_q"], cfg["incident_u"]
    alpha = np.deg2rad(cfg["receiver_half_angle_in_water_deg"])
    nquad = int(cfg["quadrature_order"])
    sizes = np.asarray(cfg["size_bins_um"],dtype=float)
    if np.hypot(q,u)>1 or not 0<alpha<=np.deg2rad(10) or nquad<4 or np.any(sizes<=0) or np.any(np.diff(sizes)<=0):
        raise ValueError("Check incident polarization, paraxial aperture, quadrature and ordered size bins.")
    medium, materials = indices(nm,cfg)
    curves, angular_rows, control_rows, directional = {}, [], [], {}
    # 先算材料与粒径相关的截面库。后续改变浓度时复用这些截面。
    for material, m in materials.items():
        is_control = material == "SiO2_control"
        grids, angular_grid = [], []
        for diameter in ([1,10,500] if is_control else sizes):
            cross, angular = kernel(diameter, nm, medium, m, alpha, nquad, angles, q, u)
            grids.append(cross)
            angular_grid.append(angular)
            if is_control:
                for w, row in zip(nm,cross):
                    control_rows.append(dict(diameter_um=diameter,nm=w,Cext_um2=row[0],Csca_um2=row[1],
                                             collected_I_um2=row[2],collected_linear_um2=row[3]))
            if is_control or diameter==sizes[np.argmin(abs(sizes-8))]:
                for line in lasers:
                    if line not in nm:
                        continue
                    for ang, row in zip(np.rad2deg(angles),angular[np.searchsorted(nm,line)]):
                        angular_rows.append(dict(material=material,diameter_um=diameter,nm=line,
                                                 theta_water_deg=ang,azimuth_deg=0,I_um2_sr=row[0],Q_um2_sr=row[1],U_um2_sr=row[2]))
        if not is_control:
            curves[material] = np.stack(grids)
        directional[material]=np.stack(angular_grid)
    random = np.random.default_rng(cfg["seed"])
    cube, meta = [], []
    # 每个母场景共享一套数加权粒径分布，生成三类和多种浓度，分类切分时必须整组处理。
    for i in range(cfg["parent_scenarios"]):
        mean = random.uniform(*cfg["number_mean_um"])
        sd = random.uniform(*cfg["number_sd_um"])
        weights = np.exp(-0.5*((sizes-mean)/sd)**2)
        weights /= weights.sum()
        group = f"design-{i:03}"
        for label, material in [("algae",cfg["algal_groups"][i%len(cfg["algal_groups"])]),("quartz","quartz"),("PS","PS")]:
            # 沿粒径轴做加权和，将数组由 粒径×波长×截面类型 压成 波长×截面类型。
            cross = np.einsum("d,dwc->wc", weights, curves[material])
            for depth in cfg["target_optical_depth_525"]:
                # 以 525 nm 的目标光学厚度反推颗粒面数密度，并检查全谱仍在稀悬液近似范围内。
                column = depth/cross[np.searchsorted(nm,525),0]
                if np.nanmax(column*cross[:,0])>0.2:
                    raise ValueError("Scenario exceeds configured thin-sample design envelope (tau > 0.2).")
                cube.append(observe(cross,column,q,u))
                meta.append(dict(sample=f"{group}-{label}-{depth}",group=group,label=label,material=material,
                                 mean_um=mean,sd_um=sd,tau525=depth,column_per_um2=column))
    out.mkdir(parents=True,exist_ok=True)
    # 分别保存用于训练的悬液响应，以及用于追溯场景、光学常数和散射角分布的文件。
    write_rows(out/"scenarios.csv",meta)
    write_rows(out/"angular_at_lasers.csv",angular_rows)
    np.savez_compressed(out/"angular_spectra.npz",nm=nm,theta_deg=np.rad2deg(angles),
                        size_bins_um=sizes,control_sizes_um=[1,10,500],channels=["I","Q","U"],**directional)
    write_rows(out/"silica_controls.csv",control_rows)
    from .referencing import referenced_stokes
    raw = np.asarray(cube)
    stokes = raw.copy()
    stokes[:,:,1:] *= raw[:,:,:1]
    matched = referenced_stokes(stokes,np.array([1.,q,u]),cfg.get("min_reference_dolp",0.05))
    save_dataset(out/"spectra.npz",matched,nm,[r["sample"] for r in meta],[r["group"] for r in meta],
                 ["simulation"]*len(meta),[r["label"] for r in meta],"simulation",schema="blank-linear-v2")
    write_json(out/"design.json",cfg)
    # Material RI with explicit missing regions and absolute-index convention.
    optical = []
    for name, m in materials.items():
        for j, wave in enumerate(nm):
            for layer, value in enumerate(m[j]*medium[j]):
                optical.append(dict(material=name,layer=layer,nm=wave,n=value.real,k=value.imag,n_medium=medium[j]))
    write_rows(out/"optical_constants.csv",optical)
