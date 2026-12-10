"""Linear DoFP camera reduction. Mosaic positions use full-frame pixel coordinates."""
import glob
from pathlib import Path
from time import perf_counter
import numpy as np
from PIL import Image

from .data import read_rows, write_rows, save_dataset
from .referencing import referenced_stokes,qualified_reference


# 把单张原始 TIFF 的 2×2 偏振马赛克还原成 ROI 平均 Stokes，并返回外 ROI 触顶像素数。
def stokes_frame(path, cfg):
    """Return raw ROI Stokes and number of saturated ROI pixels."""
    with Image.open(path) as im:
        if im.format!="TIFF" or im.n_frames!=1 or im.tag_v2.get(274,1)!=1 or im.tag_v2.get(259,1) in (6,7):
            raise ValueError(f"Expected a single original-orientation lossless TIFF: {path}")
        if im.mode=="RGB" and set(im.tag_v2.get(258,()))!={8}:
            raise ValueError("Only identical-channel RGB8 exports are supported.")
        if im.mode not in ("L","I;16","I;16L","I;16B","RGB") or im.tag_v2.get(262) not in (1,2):
            raise ValueError(f"Unsupported raw pixel type: {im.mode}")
        # 分析 ROI 必须与原始图像的偶数行列对齐，否则会交换四种偏振相位。
        x,y,w,h = cfg["roi_xywh"]
        if any(type(v)!=int or v%2 for v in (x,y,w,h)) or min(x,y)<0 or min(w,h)<2 or x+w>im.width or y+h>im.height:
            raise ValueError("ROI must contain aligned 2×2 cells inside the raw image.")
        rx,ry,rw,rh=cfg.get("qc_roi_xywh",(x,y,w,h))
        if not (0<=rx<=x and 0<=ry<=y and x+w<=rx+rw<=im.width and y+h<=ry+rh<=im.height):
            raise ValueError("The saturation-check ROI must enclose the analysis ROI.")
        # 在扣暗和增益修正前用原始 DN 检查触顶。相同像素的多个 RGB 通道只记一次。
        outer=np.asarray(im.crop((rx,ry,rx+rw,ry+rh)))
        hot=outer>=cfg["saturation_dn"]
        clips=int(np.count_nonzero(hot.any(axis=2) if hot.ndim==3 else hot))
        a = np.asarray(im.crop((x,y,x+w,y+h)))
    if a.ndim==3:
        if (a[:,:,0]!=a[:,:,1]).any() or (a[:,:,0]!=a[:,:,2]).any():
            raise ValueError("RGB image is not an identical-channel mosaic.")
        a = a[:,:,0]
    mapping = cfg["phase_angles"]
    gains = np.asarray(cfg["gain_by_phase"],float)
    if sorted(mapping)!=[0,45,90,135] or gains.shape!=(4,) or not np.all(np.isfinite(gains)&(gains>0)):
        raise ValueError("Check analyser map and calibrated gains.")
    if not 0<cfg["saturation_dn"]<=np.iinfo(a.dtype).max:
        raise ValueError("Check native detector saturation level.")
    # 按奇偶行列分别取均值并除以各相位增益，再按 0°、45°、90°、135° 的差和构成 I、Q、U。
    if "radial_interval_px" in cfg:
        cx,cy = cfg["center_xy_px"]
        lower,upper = cfg["radial_interval_px"]
        yy,xx = np.ogrid[0:h:2,0:w:2]
        r2 = (x+xx+.5-cx)**2+(y+yy+.5-cy)**2
        mask = (r2>=lower**2)&(r2<upper**2)
        if not mask.any():
            raise ValueError("Calibrated ring contains no full analyser cells.")
        phase = {p:a[(i//2)::2,(i%2)::2][mask].sum(dtype=float)/gains[i] for i,p in enumerate(mapping)}
    else:
        phase = {p:a[(i//2)::2,(i%2)::2].mean(dtype=float)/gains[i] for i,p in enumerate(mapping)}
    s = np.array([sum(phase.values())/2,phase[0]-phase[90],phase[45]-phase[135]])
    return s, clips


# 读取清单 glob 对应的一组原始帧，保留路径集合用于检查是否误用了同一张帧。
def batch(pattern, base, cfg):
    paths = sorted(glob.glob(str(base/pattern))) if pattern else []
    if not paths:
        raise ValueError(f"No raw frames matched {pattern}")
    frames, clipped = zip(*(stokes_frame(path,cfg) for path in paths))
    return np.array(frames),sum(clipped),{Path(p).resolve() for p in paths}


# 从采集清单生成样品×波长×三通道数据、质控表和空白跨日波动统计。
def reduce_measurements(manifest, config, out):
    rows = read_rows(manifest)
    if not rows:
        raise ValueError("Acquisition manifest contains no measurements.")
    base = Path(manifest).resolve().parent
    records, metadata, seen, used_sample = [], {}, set(), set()
    used_references = set()
    for row in rows:
        sample, group, day, label = (row[k].strip() for k in ("sample_id","group_id","day","label"))
        wave = float(row["wavelength_nm"])
        if not all((sample,group,day,label,row["settings_id"].strip())) or not np.isfinite(wave) or wave<=0:
            raise ValueError("A sample, preparation group, date, label, settings ID and wavelength are required.")
        # 一条样品与波长组合只能有一行；同一样品的批次、日期和类别必须一致。
        if (sample,wave) in seen or metadata.setdefault(sample,(group,day,label))!=(group,day,label):
            raise ValueError("Inconsistent sample metadata or duplicate sample/laser.")
        seen.add((sample,wave))
        cfg = {**config, **config.get("wavelength_overrides",{}).get(f"{wave:g}",{})}
        t0 = perf_counter()
        readings, files, clipped = {}, [], 0
        # 四组分别为暗场、前空白、样品、后空白，组间不能共用原始帧。
        for role in ("dark","blank_before","sample","blank_after"):
            stack, clips, paths = batch(row[role+"_glob"],base,cfg)
            if any(paths & previous for previous in files):
                raise ValueError(f"{sample}: acquisition roles share frames")
            if paths & used_sample:
                raise ValueError("A sample frame was reused in another acquisition role.")
            if role=="sample":
                if paths & used_references:
                    raise ValueError("An independent sample used a reference frame.")
                used_sample.update(paths)
            else:
                used_references.update(paths)
            files.append(paths)
            readings[role] = stack
            clipped += clips
        # 先扣同设置暗场，再取前后空白的平均 Stokes 作为参考。
        dark = readings["dark"].mean(axis=0)
        pre, sample_s, post = (readings[k].mean(axis=0)-dark for k in ("blank_before","sample","blank_after"))
        ref = (pre+post)/2
        sd = readings["dark"][:,0].std(ddof=1) if len(readings["dark"])>=2 else np.nan
        # 依据暗场时间波动和配置下限设强度门槛。触顶或弱信号留下质控记录，光谱特征留为 NaN。
        floor = max(cfg["min_s0_dn"],cfg["dark_sigma_factor"]*sd)
        qc = "ok"
        if clipped: qc = "saturated"
        elif not np.isfinite(sd): qc = "need_repeated_dark"
        elif min(pre[0],post[0],sample_s[0])<=floor: qc = "low_signal"
        T,q,u,dolp,angle,bt,bq,bu = [np.nan]*8
        if qc=="ok":
            # Tapp 是相对空白强度；q 和 u 用样品自身扣暗后的 I 归一化。
            T = sample_s[0]/ref[0]
            q,u = sample_s[1:]/sample_s[0]
            dolp = np.hypot(q,u)
            # 偏振信号超过暗场波动阈值才报告 AoLP。线偏振角是 Stokes 平面方向的一半，并按 180° 折返。
            if np.hypot(*sample_s[1:])>cfg["dark_sigma_factor"]*np.linalg.norm(readings["dark"][:,1:].std(axis=0,ddof=1)):
                angle = np.rad2deg(np.arctan2(u,q))/2 % 180
            bt = post[0]/pre[0]-1
            bq,bu = post[1:]/post[0]-pre[1:]/pre[0]
        min_dolp=cfg.get("min_reference_dolp",0.05)
        corrected = referenced_stokes(sample_s,qualified_reference(pre,post,min_dolp,floor),min_dolp,min_i=floor) if qc=="ok" else np.full(3,np.nan)
        records.append(dict(sample=sample,group=group,day=day,label=label,nm=wave,settings=row["settings_id"],
                            parallel=corrected[1],perpendicular=corrected[2],
                            polarization_valid=bool(np.isfinite(corrected[1])),
                            S0=sample_s[0],S1=sample_s[1],S2=sample_s[2],Tapp=T,q=q,u=u,DoLP=dolp,AoLP_deg=angle,
                            blank_delta_T=bt,blank_delta_q=bq,blank_delta_u=bu,blank_S0=ref[0],
                            blank_q=ref[1]/ref[0] if qc=="ok" else np.nan,blank_u=ref[2]/ref[0] if qc=="ok" else np.nan,
                            qc=qc,saturated_pixels=clipped,frames=len(readings["sample"]),dark_S0_sd=sd,
                            image_to_features_ms=1000*(perf_counter()-t0)))
    out.mkdir(parents=True,exist_ok=True)
    write_rows(out/"measurements.csv",records)
    ids = sorted(metadata)
    nm = np.array(sorted({r["nm"] for r in records}))
    # 在统一的样品和波长网格中回填通过质控的特征，未采波长仍然是 NaN。
    cube = np.full((len(ids),len(nm),3),np.nan)
    for r in records:
        cube[ids.index(r["sample"]),np.searchsorted(nm,r["nm"])]=[r[k] for k in ("Tapp","parallel","perpendicular")]
    save_dataset(out/"spectra.npz",cube,nm,ids,*zip(*(metadata[k] for k in ids)),domain="measurement",schema="blank-linear-v2")
    # 只用质控通过的参考空白，先在同日平均，再用不同日期的均值估算跨日标准差。
    baseline = []
    for j,w in enumerate(nm):
        daily = {}
        for r in records:
            if r["nm"]==w and r["qc"]=="ok":
                daily.setdefault(r["day"],[]).append([r["blank_S0"],r["blank_q"],r["blank_u"]])
        means = np.array([np.mean(v,axis=0) for v in daily.values()])
        sigma = np.full(3,np.nan)
        if len(means)>=2:
            sigma = means.std(axis=0,ddof=1)
            sigma[0] /= means[:,0].mean()
        baseline.append(dict(nm=w,days=len(means),Tapp_sd=sigma[0],q_sd=sigma[1],u_sd=sigma[2]))
    write_rows(out/"reference_drift.csv",[dict(nm=r["nm"],days=r["days"],
        relative_reference_I_sd=r["Tapp_sd"],reference_q_sd=r["q_sd"],reference_u_sd=r["u_sd"]) for r in baseline])
    variation = []
    for w in nm:
        config_ids = {r["settings"] for r in records if r["nm"]==w}
        if len(config_ids)!=1:
            raise ValueError("Reduce matched settings separately when estimating blank variation.")
        blanks = [r for r in records if r["nm"]==w and r["label"]=="blank" and r["qc"]=="ok"]
        day_count = len({r["day"] for r in blanks})
        stats = dict(nm=w,settings=next(iter(config_ids)),days=day_count,independent_blanks=len(blanks),
                     schema="blank-linear-v2")
        for ch,key in zip(("Tapp","q","u"),("Tapp","parallel","perpendicular")):
            values=[r[key] for r in blanks if np.isfinite(r[key])]
            valid_days={r["day"] for r in blanks if np.isfinite(r[key])}
            stats[ch+"_sd"]=np.std(values,ddof=1) if len(valid_days)>=2 else np.nan
        variation.append(stats)
    write_rows(out/"blank_variation.csv",variation)
