"""Reduce paired direct/blocked raw TIFF acquisitions to the simulation's feature panel."""
from pathlib import Path

import numpy as np

from .data import LABELS,read_rows,write_rows
from .imaging import batch
from .referencing import panel
from .shape_observations import channel_names


def blank_statistics(records,channels):
    variation,drift=[],[]
    for wave,settings in sorted({(r["nm"],r["settings"]) for r in records}):
        rows=[r for r in records if (r["nm"],r["settings"])==(wave,settings) and r["qc"] in ("ok","weak_reference")]
        blanks=[r for r in rows if r["label"]=="blank"]
        item=dict(nm=wave,settings=settings,independent_blanks=len(blanks),
                  days=len({r["day"] for r in blanks}),schema="shape-reference-v1")
        for ch in channels:
            valid=[r for r in blanks if np.isfinite(r[ch])]
            item[ch+"_sd"]=np.std([r[ch] for r in valid],ddof=1) if len({r["day"] for r in valid})>=2 else np.nan
        variation.append(item)
        days=sorted({r["day"] for r in rows})
        daily=[np.mean([r["direct_reference_I_dn"] for r in rows if r["day"]==day]) for day in days]
        drift.append(dict(nm=wave,settings=settings,days=len(days),
                     relative_reference_I_sd=np.std(daily,ddof=1)/np.mean(daily) if len(days)>=2 else np.nan))
    return variation,drift


def reduce_shape_measurements(manifest,config,shape_design,out):
    edges = np.asarray(shape_design["ring_edges_water_deg"],float)
    channels = channel_names(edges)
    records = []
    seen,exposed,reference_files = set(),set(),set()
    metadata = {}
    batch_roles = {}
    base = Path(manifest).resolve().parent
    for row in read_rows(manifest):
        ident,day,settings,group,label = [row[k].strip() for k in ("sample_id","day","settings_id","group_id","label")]
        wave = float(row["wavelength_nm"])
        if not all((ident,day,settings,group,label)) or not np.isfinite(wave) or wave<=0 or (ident,wave) in seen:
            raise ValueError("Incomplete or duplicate paired acquisition")
        shape=row.get("shape","").strip()
        material_batch=row.get("material_batch","").strip()
        role="qc_only"
        if label in LABELS:
            if not shape or not material_batch:
                raise ValueError("Record actual particle shape and material batch for physical classification samples.")
            role="blind_morphology" if label=="PS" and shape!="sphere" else "development"
            if row.get("split_role","").strip()=="blind_morphology":
                role="blind_morphology"
            for batch_key in (("material",label,material_batch),("preparation",group)):
                if batch_roles.setdefault(batch_key,role)!=role:
                    raise ValueError("Mark the whole shared material/preparation batch split_role=blind_morphology.")
        info=(day,group,label,shape,material_batch,role)
        if metadata.setdefault(ident,info)!=info:
            raise ValueError("Inconsistent metadata across laser lines")
        seen.add((ident,wave))
        cfg = {**config,**config.get("wavelength_overrides",{}).get(f"{wave:g}",{})}
        rad = np.asarray(cfg["ring_radii_px"],float)
        if (not np.array_equal(cfg["ring_edges_water_deg"],edges) or len(rad)!=len(edges)
                or not np.isfinite(rad).all() or rad[0]!=0 or min(np.diff(rad))<=0):
            raise ValueError("Supply pixel radii calibrated to the design's water-angle edges.")
        x,y,w,h=cfg["roi_xywh"]
        cx,cy=cfg["center_xy_px"]
        if min(cx-x+.5,cy-y+.5,x+w-.5-cx,y+h-.5-cy)<rad[-1]:
            raise ValueError("The analysis ROI must enclose the calibrated aperture.")
        factor=float(cfg["blocked_to_direct_scale"])
        if not np.isfinite(factor) or factor<=0:
            raise ValueError("Calibrate the blocked/direct radiometric scale")
        roles_used,local_samples=set(),set()
        def acquire(geometry,interval,first):
            means = []
            hits = 0
            minimum = cfg.get("min_frames",20)
            for role in ("dark","blank_before","sample","blank_after"):
                spec=row[geometry+"_"+role+"_glob"]
                camera={**cfg,"radial_interval_px":interval}
                frames,clipped,files=batch(spec,base,camera)
                if len(frames)<minimum:
                    raise ValueError(f"{ident} {role}: need at least {minimum} raw frames")
                if first:
                    if files & roles_used or files & exposed or (role=="sample" and files & reference_files):
                        raise ValueError("A sample or acquisition role reused raw frames")
                    roles_used.update(files)
                    if role=="sample":
                        local_samples.update(files)
                    else:
                        reference_files.update(files)
                means.append(frames.mean(axis=0))
                hits+=clipped
            return np.array(means),hits
        direct,clips=acquire("direct",(0,rad[-1]),True)
        blocked=[]
        for j,(low,high) in enumerate(zip(rad[1:-1],rad[2:])):
            values,clipped=acquire("blocked",(low,high),j==0)
            if j==0:
                clips+=clipped
            blocked.append(values*factor)
        exposed.update(local_samples)
        # min_i is in summed analyser-cell DN; intensity QC is specific to this aperture.
        v=panel(direct,blocked,cfg.get("min_reference_dolp",.05),cfg["min_s0_dn"])
        if clips:
            v[:]=np.nan
        pre,post=direct[[1,3],0]-direct[0,0]
        record=dict(sample=ident,day=day,settings=settings,group=group,label=label,nm=wave,
                    shape=shape,material_batch=material_batch,split_role=role,
                    qc="saturated" if clips else ("low_signal" if not np.isfinite(v[0]) else
                        "ok" if np.isfinite(v).all() else "weak_reference"),
                    direct_reference_I_dn=(pre+post)/2,direct_reference_I_change=post/pre-1 if pre>0 else np.nan,
                    saturated_pixels=clips)
        records.append({**record,**dict(zip(channels,v))})
    if not records:
        raise ValueError("Empty paired manifest")
    write_rows(out/"measurements.csv",records)
    variation,drift=blank_statistics(records,channels)
    write_rows(out/"blank_variation.csv",variation)
    write_rows(out/"reference_drift.csv",drift)
    ids=sorted(metadata)
    nm=sorted({r["nm"] for r in records})
    cube=np.full((len(ids),len(nm),len(channels)),np.nan)
    for r in records:
        cube[ids.index(r["sample"]),nm.index(r["nm"])]=[r[c] for c in channels]
    np.savez_compressed(out/"referenced.npz",X=cube,nm=nm,channels=channels,sample=ids,
                        parent=[metadata[i][1] for i in ids],day=[metadata[i][0] for i in ids],
                        label=[metadata[i][2] for i in ids],shape=[metadata[i][3] for i in ids],
                        material_batch=[metadata[i][4] for i in ids],split_role=[metadata[i][5] for i in ids],
                        schema="shape-reference-v1",domain="measurement")

