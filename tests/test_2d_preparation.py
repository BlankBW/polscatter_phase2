"""Offline acceptance of the 2D workflows using small synthetic TIFFs."""
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from PIL import Image

from polscatter.data import ROOT, read_config, read_rows, write_json, write_rows


# 把已知灰度的 2×2 单元扩展成多帧小图，用于构造可核算的 Stokes 输入。
def write_frames(folder, cell, count):
    tile = np.array(cell, dtype="uint8").reshape(2, 2)
    image = Image.fromarray(np.tile(tile, (2, 2)))
    for i in range(count):
        image.save(folder / f"frame{i:02d}.tiff")


# 使用临时目录和人工 TIFF，从正常命令行入口检查整条 2D 处理链。
class PreparationTests(unittest.TestCase):
    # 同时验证建批、角度复测通过与触顶失败，以及两条波长分别统计跨日空白。
    def test_two_day_batch(self):
        # 调用与实际实验相同的脚本入口，命令一旦失败就让测试失败。
        def run(*args):
            subprocess.run([sys.executable, *map(str, args)], cwd=ROOT, check=True,
                           stdout=subprocess.DEVNULL)

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            batch = root / "synthetic"
            run("prepare_2d.py", "--out", batch, "--lines", 525, 680)
            manifest = batch / "acquisition.csv"
            rows = read_rows(manifest)
            self.assertEqual(len(rows), 4)
            self.assertTrue(all(r["day"] == r["settings_id"] == "" for r in rows))
            self.assertFalse(list(batch.rglob("*.tif*")))
            cfg = read_config(batch / "camera_reference.json")
            cfg.update(roi_xywh=[0, 0, 4, 4], qc_roi_xywh=[0, 0, 4, 4])
            camera = batch / "camera.json"
            write_json(camera, cfg)

            angles = batch / "angles"
            write_frames(angles / "dark", [5, 5, 5, 5], 20)
            for group, tile in (("A000_01", [85, 55, 55, 25]),
                                ("A022p5_01", [76, 34, 76, 34]),
                                ("A000_02", [85, 55, 55, 25])):
                write_frames(angles / "raw" / group, tile, 20)
            angle_out = root / "angles_qc"
            run("check_retest.py", angles, "--camera", camera, "--rotation-sign", 1, "--out", angle_out)
            qc = read_config(angle_out / "qc.json")
            self.assertTrue(qc["zero_clipping_and_angle_checks_passed"])
            self.assertEqual([float(r["relative_error_deg"]) for r in read_rows(angle_out / "angles.csv")],
                             [0, 0, 0])
            # Saturation in the dark must invalidate an otherwise identical series.
            write_frames(angles / "dark", [255, 255, 255, 255], 1)
            failed_out = root / "clipped"
            run("check_retest.py", angles, "--camera", camera, "--rotation-sign", 1, "--out", failed_out)
            self.assertFalse(read_config(failed_out / "qc.json")["zero_clipping_and_angle_checks_passed"])

            # 分别构造两个日期的参考空白，便于与手算的样本标准差核对。
            for row in rows:
                day_one = "day_1/" in row["dark_glob"]
                row["day"] = "2000-01-01" if day_one else "2000-01-02"
                row["settings_id"] = "synthetic-" + row["wavelength_nm"]
                # On the second day S0 increases from 100 to 120 and q from 0 to 1/3.
                blank = [55]*4 if day_one else [85, 65, 65, 45]
                for role in ("dark", "blank_before", "sample", "blank_after"):
                    folder = (batch / row[role + "_glob"]).parent
                    write_frames(folder, [5]*4 if role == "dark" else blank, 2)
            write_rows(manifest, rows)
            reduced = root / "reduced"
            run("phase2.py", "reduce", manifest, "--camera", camera, "--out", reduced)
            stats = read_rows(reduced / "blank_variation.csv")
            self.assertEqual([float(r["nm"]) for r in stats], [525, 680])
            for record in stats:
                self.assertEqual(int(record["days"]), 2)
                self.assertEqual(float(record["Tapp_sd"]),0)
                self.assertTrue(np.isnan(float(record["q_sd"])))  # First day is unpolarized.
            for record in read_rows(reduced / "reference_drift.csv"):
                np.testing.assert_allclose([float(record[k]) for k in ("relative_reference_I_sd","reference_q_sd","reference_u_sd")],
                                           [np.std([100,120],ddof=1)/110,np.std([0,1/3],ddof=1),0])
            self.assertTrue(all(r["qc"] == "ok" for r in read_rows(reduced / "measurements.csv")))
