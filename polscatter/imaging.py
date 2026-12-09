"""Linear DoFP camera reduction. Mosaic positions use full-frame pixel coordinates."""
import glob
from pathlib import Path
from time import perf_counter
import numpy as np
from PIL import Image

from .data import read_rows, write_rows, save_dataset


def stokes_frame(path, cfg):
    """Return raw ROI Stokes and number of saturated ROI pixels."""
    with Image.open(path) as im:
        if im.format!="TIFF" or im.n_frames!=1 or im.tag_v2.get(274,1)!=1 or im.tag_v2.get(259,1) in (6,7):
            raise ValueError(f"Expected a single original-orientation lossless TIFF: {path}")
        if im.mode=="RGB" and set(im.tag_v2.get(258,()))!={8}:
            raise ValueError("Only identical-channel RGB8 exports are supported.")
        if im.mode not in ("L","I;16","I;16L","I;16B","RGB") or im.tag_v2.get(262) not in (1,2):
            raise ValueError(f"Unsupported raw pixel type: {im.mode}")
        x,y,w,h = cfg["roi_xywh"]
        if any(type(v)!=int or v%2 for v in (x,y,w,h)) or min(x,y)<0 or min(w,h)<2 or x+w>im.width or y+h>im.height:
            raise ValueError("ROI must contain aligned 2×2 cells inside the raw image.")
        rx,ry,rw,rh=cfg.get("qc_roi_xywh",(x,y,w,h))
        if not (0<=rx<=x and 0<=ry<=y and x+w<=rx+rw<=im.width and y+h<=ry+rh<=im.height):
            raise ValueError("The saturation-check ROI must enclose the analysis ROI.")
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
    phase = {p:a[(i//2)::2,(i%2)::2].mean(dtype=float)/gains[i] for i,p in enumerate(mapping)}
    s = np.array([sum(phase.values())/2,phase[0]-phase[90],phase[45]-phase[135]])
    return s, clips


def batch(pattern, base, cfg):
    paths = sorted(glob.glob(str(base/pattern))) if pattern else []
    if not paths:
        raise ValueError(f"No raw frames matched {pattern}")
    frames, clipped = zip(*(stokes_frame(path,cfg) for path in paths))
    return np.array(frames),sum(clipped),set(map(Path,paths))


def reduce_measurements(manifest, config, out):
    rows = read_rows(manifest)
    if not rows:
        raise ValueError("Acquisition manifest contains no measurements.")
    base = Path(manifest).resolve().parent
    records, metadata, seen, used_sample = [], {}, set(), set()
    for row in rows:
        sample, group, day, label = (row[k].strip() for k in ("sample_id","group_id","day","label"))
        wave = float(row["wavelength_nm"])
        if not all((sample,group,day,label,row["settings_id"].strip())) or not np.isfinite(wave) or wave<=0:
            raise ValueError("A sample, preparation group, date, label, settings ID and wavelength are required.")
        if (sample,wave) in seen or metadata.setdefault(sample,(group,day,label))!=(group,day,label):
            raise ValueError("Inconsistent sample metadata or duplicate sample/laser.")
        seen.add((sample,wave))
        cfg = {**config, **config.get("wavelength_overrides",{}).get(f"{wave:g}",{})}
        t0 = perf_counter()
        readings, files, clipped = {}, [], 0
        for role in ("dark","blank_before","sample","blank_after"):
            stack, clips, paths = batch(row[role+"_glob"],base,cfg)
            if any(paths & previous for previous in files):
                raise ValueError(f"{sample}: acquisition roles share frames")
            if role=="sample":
                if paths & used_sample:
                    raise ValueError("A sample frame was assigned to two measurements.")
                used_sample.update(paths)
            files.append(paths)
            readings[role] = stack
            clipped += clips
        dark = readings["dark"].mean(axis=0)
        pre, sample_s, post = (readings[k].mean(axis=0)-dark for k in ("blank_before","sample","blank_after"))
        ref = (pre+post)/2
        sd = readings["dark"][:,0].std(ddof=1) if len(readings["dark"])>=2 else np.nan
        floor = max(cfg["min_s0_dn"],cfg["dark_sigma_factor"]*sd)
        qc = "ok"
        if clipped: qc = "saturated"
        elif not np.isfinite(sd): qc = "need_repeated_dark"
        elif min(pre[0],post[0],sample_s[0])<=floor: qc = "low_signal"
        T,q,u,dolp,angle,bt,bq,bu = [np.nan]*8
        if qc=="ok":
            T = sample_s[0]/ref[0]
            q,u = sample_s[1:]/sample_s[0]
            dolp = np.hypot(q,u)
            if np.hypot(*sample_s[1:])>cfg["dark_sigma_factor"]*np.linalg.norm(readings["dark"][:,1:].std(axis=0,ddof=1)):
                angle = np.rad2deg(np.arctan2(u,q))/2 % 180
            bt = post[0]/pre[0]-1
            bq,bu = post[1:]/post[0]-pre[1:]/pre[0]
        records.append(dict(sample=sample,group=group,day=day,label=label,nm=wave,settings=row["settings_id"],
                            S0=sample_s[0],S1=sample_s[1],S2=sample_s[2],Tapp=T,q=q,u=u,DoLP=dolp,AoLP_deg=angle,
                            blank_delta_T=bt,blank_delta_q=bq,blank_delta_u=bu,blank_S0=ref[0],
                            blank_q=ref[1]/ref[0] if qc=="ok" else np.nan,blank_u=ref[2]/ref[0] if qc=="ok" else np.nan,
                            qc=qc,saturated_pixels=clipped,frames=len(readings["sample"]),dark_S0_sd=sd,
                            image_to_features_ms=1000*(perf_counter()-t0)))
    out.mkdir(parents=True,exist_ok=True)
    write_rows(out/"measurements.csv",records)
    ids = sorted(metadata)
    nm = np.array(sorted({r["nm"] for r in records}))
    cube = np.full((len(ids),len(nm),3),np.nan)
    for r in records:
        cube[ids.index(r["sample"]),np.searchsorted(nm,r["nm"])]=[r[k] for k in ("Tapp","q","u")]
    save_dataset(out/"spectra.npz",cube,nm,ids,*zip(*(metadata[k] for k in ids)),domain="measurement")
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
    write_rows(out/"blank_variation.csv",baseline)
