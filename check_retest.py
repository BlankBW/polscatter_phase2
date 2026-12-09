"""Score the three 525 nm angles of a no-film retest in Phase1 folder layout."""
import argparse
from pathlib import Path

import numpy as np

from phase2 import new_run
from polscatter.data import read_config, write_json, write_rows
from polscatter.imaging import stokes_frame


def read_group(folder, camera):
    paths = sorted(p for p in folder.iterdir() if p.suffix.lower() in (".tif", ".tiff"))
    if len(paths) < 20:
        raise ValueError(f"{folder}: expected at least 20 raw frames (Phase1 protocol), found {len(paths)}")
    frames, clips = zip(*(stokes_frame(p, camera) for p in paths))
    return np.array(frames), sum(clips)


def check(run, config, sign, out):
    camera = {**config, **config.get("wavelength_overrides", {}).get("525", {})}
    dark, dark_clips = read_group(run / "dark", camera)
    offset = dark.mean(axis=0)
    dark_sd = dark[:, 0].std(ddof=1)
    rows = []
    for group, angle in (("A000_01", 0), ("A022p5_01", 22.5), ("A000_02", 0)):
        frames, clips = read_group(run / "raw" / group, camera)
        s0, s1, s2 = frames.mean(axis=0) - offset
        length = np.hypot(s1, s2)
        bright = s0 > max(5 * dark_sd, camera["min_s0_dn"])
        aolp = np.degrees(np.arctan2(s2, s1)) / 2 % 180 if bright and length > 0 else np.nan
        if not rows:
            first_angle, first_s0 = aolp, s0
        error = (aolp - first_angle - sign * angle + 90) % 180 - 90
        rows.append(dict(group=group, stage_deg=angle, frames=len(frames), outer_clip_pixels=clips,
                         S0=s0, S1=s1, S2=s2, DoLP=length/s0 if bright else np.nan,
                         AoLP_deg=aolp, relative_error_deg=error,
                         angle_within_3deg=bool(abs(error) <= 3) if group != "A000_01" else ""))
    write_rows(out / "angles.csv", rows)
    passed = (dark_clips == 0 and all(r["outer_clip_pixels"] == 0 for r in rows)
              and all(r["angle_within_3deg"] for r in rows[1:]))
    dolp_delta = rows[-1]["DoLP"] - rows[0]["DoLP"]
    write_json(out / "qc.json", dict(
        source=str(run.resolve()), camera=camera, rotation_sign=sign,
        dark_frames=len(dark), dark_clip_pixels=dark_clips, dark_S0_sd=dark_sd,
        zero_clipping_and_angle_checks_passed=passed,
        return_S0_change_pct=100*(rows[-1]["S0"]/first_s0-1) if first_s0 > 0 else None,
        return_DoLP_change=dolp_delta if np.isfinite(dolp_delta) else None,
    ))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Batch containing dark/ and raw/ subdirectories")
    parser.add_argument("--camera", type=Path, required=True, help="Camera configuration for this optical setup")
    parser.add_argument("--rotation-sign", type=int, choices=(-1, 1), required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with new_run(args.out) as output:
        check(args.run, read_config(args.camera), args.rotation_sign, output)
