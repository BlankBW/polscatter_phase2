"""Reproducible numerical checks, with optional replay of an existing Phase1/v01 run."""
import argparse
import os
from pathlib import Path
import numpy as np
from polscatter.data import ROOT, read_config, read_rows, write_rows
from phase2 import new_run


# 检验散射数值收敛。提供阶段一目录时，额外从原始帧回放旧批结果。
def main():
    cli=argparse.ArgumentParser()
    cli.add_argument("--out",type=Path,required=True)
    cli.add_argument("--phase1",type=Path,help="Phase1 run containing raw/, dark/, results/v01/")
    args=cli.parse_args()
    os.environ.setdefault("MIEPYTHON_USE_JIT","1")
    os.environ.setdefault("NUMBA_CACHE_DIR",str(ROOT/".cache/numba"))
    from polscatter.physics import indices,kernel
    from polscatter.imaging import stokes_frame
    cfg=read_config(ROOT/"config/study.json")
    with new_run(args.out) as out:
        wavelengths=np.arange(523,527.01,.125)
        medium,mats=indices(wavelengths,cfg)
        rows=[]
        for d in [1,10,500]:
            inputs=(d,wavelengths,medium,mats["SiO2_control"],np.deg2rad(2))
            # 用较低与较高的角积分阶数比较变化，再用细波长网格检查 1 nm 插值误差。
            low,_=kernel(*inputs,32,np.array([]),1,0)
            high,_=kernel(*inputs,2*(int(np.ceil(np.pi*d*medium.max()/.523*np.deg2rad(2)))+32),np.array([]),1,0)
            grid=np.arange(0,len(wavelengths),8)
            for col,name in enumerate(["Cext","Csca","collected_I","collected_linear"]):
                interp=np.interp(wavelengths,wavelengths[grid],high[grid,col])
                rows.append(dict(diameter_um=d,quantity=name,
                                 max_relative_quadrature_change=float(np.max(abs(low[:,col]/high[:,col]-1))),
                                 max_relative_1nm_interpolation_error=float(np.max(abs(interp/high[:,col]-1)))))
        write_rows(out/"numerical_convergence.csv",rows)
        # 旧批回放使用当时的相位映射和 ROI，从 TIFF 重算 Stokes 与触顶数，对照原汇总。
        if args.phase1:
            run=args.phase1
            old=read_config(run/"results/v01/config_used.json")
            cam=read_config(ROOT/"config/camera.json")
            cam.update(roi_xywh=old["inner_roi"],qc_roi_xywh=old["outer_roi"],phase_angles=old["phase_angles"])
            dark=np.mean([stokes_frame(f,cam)[0] for f in sorted((run/"dark").glob("*.tif*"))],axis=0)
            replay=[]
            for record in read_rows(run/"results/v01/summary.csv"):
                frames=sorted((run/"raw"/record["group"]).glob("*.tif*"))
                s,clips=zip(*(stokes_frame(f,cam) for f in frames))
                value=np.mean(s,axis=0)-dark
                target=np.array([float(record[k]) for k in ("S0","S1","S2")])
                np.testing.assert_allclose(value,target,atol=1e-5)
                if len(frames)!=int(record["frames"]) or sum(clips)!=int(record["clip_pixels_total"]):
                    raise ValueError(f"Baseline replay disagrees for {record['group']}")
                replay.append(dict(group=record["group"],frames=len(frames),outer_clip_pixels=sum(clips),
                                   max_abs_stokes_error_DN=np.max(abs(target-value)),AoLP_deg=np.rad2deg(np.arctan2(value[2],value[1]))/2%180))
            write_rows(out/"phase1_replay.csv",replay)

if __name__=="__main__":
    main()
