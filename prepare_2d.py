"""Prepare an empty no-film retest batch and a two-day blank manifest."""
import argparse
import math
from pathlib import Path
from shutil import copyfile

from phase2 import new_run
from polscatter.data import ROOT, write_rows


def prepare(out, lines):
    if not all(math.isfinite(w) and w > 0 for w in lines) or len(set(lines)) != len(lines):
        raise ValueError("Use distinct positive wavelengths in nm.")
    copyfile(ROOT / "config/camera.json", out / "camera_reference.json")
    for folder in ("pilot", "dark", "raw/A000_01", "raw/A022p5_01", "raw/A000_02"):
        (out / "angles" / folder).mkdir(parents=True)
    rows = []
    for day_slot in (1, 2):
        for line_idx, wave in enumerate(lines, 1):
            base = Path("blanks") / f"day_{day_slot}" / f"line_{line_idx:02d}"
            sample = f"blank-d{day_slot}-l{line_idx:02d}"
            row = dict(sample_id=sample, group_id=sample, day="", label="blank", wavelength_nm=wave)
            for role in ("dark", "blank_before", "sample", "blank_after"):
                folder = base / role
                (out / folder).mkdir(parents=True)
                row[role + "_glob"] = (folder / "*.tif*").as_posix()
            row["settings_id"] = ""
            rows.append(row)
    write_rows(out / "acquisition.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--lines", type=float, nargs="+", required=True, help="Blank acquisition wavelengths in nm")
    args = parser.parse_args()
    with new_run(args.out) as batch:
        prepare(batch, args.lines)
