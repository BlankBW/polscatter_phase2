import tempfile
import unittest
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.special import roots_legendre
import miepython

from polscatter.benchmark import coefficients, fused, scores
from polscatter.data import ROOT, read_config, write_rows, read_rows, load_dataset, save_dataset, select_lines
from polscatter.imaging import reduce_measurements
from polscatter.physics import kernel, observe, indices
from polscatter.evaluate import partition, pipeline, transfer


# 用可解析或可交叉验证的结果检查散射核和光谱覆盖。
class PhysicsTests(unittest.TestCase):
    # 比较全立体角积分和独立求解器的截面，再检查均匀双层球极限及零浓度。
    def test_scattering_cross_section_and_blank(self):
        # Spherical closed-surface integral, independent miepython efficiency and
        # homogeneous-index limit of a two-layer particle.
        mu,weights=roots_legendre(120)
        nm=np.array([525.])
        host=np.array([1.334])
        rel=np.array([[1.18+.005j]])
        scalar,stokes=kernel(1.,nm,host,rel,0.04,24,np.arccos(mu),0,0)
        check=2*np.pi*(weights@stokes[0,:,0])
        self.assertAlmostEqual(check,scalar[0,1],places=9)
        x=np.pi*host[0]/.525
        qext=miepython.efficiencies_mx(rel[0,0].conjugate(),x)[0]
        self.assertAlmostEqual(qext*np.pi/4,scalar[0,0],places=9)
        shells,_=kernel(1.,nm,host,np.repeat(rel,2,axis=1),0.04,24,np.arccos(mu),0,0)
        np.testing.assert_allclose(scalar,shells,rtol=1e-9)
        np.testing.assert_allclose(observe(scalar,0,.6,.4),[[1,.6,.4]])

    # 检查波段缺失标记，并确认截取波长不会改动同一波长的材料参数。
    def test_coverage_and_grid_independence(self):
        cfg=read_config(ROOT/"config/study.json")
        waves=np.array([350.,400.,525.,800.])
        host,materials=indices(waves,cfg)
        _,one=indices(waves[2:3],cfg)
        self.assertTrue(np.isfinite(materials["PS"]).all())
        for g in cfg["algal_groups"]:
            self.assertTrue(np.isnan(materials[g][0]).all())
            np.testing.assert_allclose(one[g][0],materials[g][2])
            self.assertTrue(np.all(materials[g][1:].imag>=0))


# 用人工构造的 TIFF 验证扣暗、空白归一化、偏振分量和触顶筛除。
class CameraTests(unittest.TestCase):
    # 使用已知像素值拼成小幅马赛克，核对归约后特征及质控标记。
    def test_bracketed_blank_saturation_and_stokes(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            # 把一个 2×2 偏振单元重复成小图并写成 TIFF。
            def image(name,cell):
                a=np.tile(np.array(cell,dtype="uint8").reshape(2,2),(2,2))
                Image.fromarray(a).save(p/(name+".tif"))
            for name,cell in {"dark1":[5]*4,"dark2":[5]*4,"pre":[55]*4,"post":[55]*4,
                              "sample":[45,18,22,15],"clip":[255]*4}.items():
                image(name,cell)
            cfg=read_config(ROOT/"config/camera.json")
            cfg["roi_xywh"]=[0,0,4,4]
            cfg["qc_roi_xywh"]=[0,0,4,4]
            record=dict(sample_id="x",group_id="p1",day="d1",label="algae",wavelength_nm=525,
                        dark_glob="dark*.tif",blank_before_glob="pre.tif",sample_glob="sample.tif",
                        blank_after_glob="post.tif",settings_id="same")
            write_rows(p/"input.csv",[record,{**record,"sample_id":"y","sample_glob":"clip.tif"}])
            reduce_measurements(p/"input.csv",cfg,p/"out")
            measured=load_dataset(p/"out/spectra.npz")
            np.testing.assert_allclose(measured["X"][0,0],[.4,np.nan,np.nan],equal_nan=True)
            self.assertEqual(str(measured["schema"]),"blank-linear-v2")
            record=read_rows(p/"out/measurements.csv")[0]
            np.testing.assert_allclose([float(record["q"]),float(record["u"])], [.75,.1])
            self.assertTrue(np.isnan(measured["X"][1]).all())
            self.assertEqual(read_rows(p/"out/measurements.csv")[1]["qc"],"saturated")


# 检查两种模型打分、波长匹配和按日期留出。
class ModelsTests(unittest.TestCase):
    # 同一输入比较显式与合并打分，并检查仿真可插值、实测须匹配的分支。
    def test_affine_equivalence_and_lines(self):
        rng=np.random.default_rng(1)
        x=rng.normal(size=(48,18))
        pipe=pipeline(5,1).fit(x,np.tile(["PS","algae","quartz"],16))
        for state in (coefficients(pipe),fused(coefficients(pipe))):
            np.testing.assert_allclose(scores(state,x),pipe.decision_function(x),atol=1e-10)
        cube=np.ones((5,3,3))
        cube[:,1,:]*=2
        np.testing.assert_allclose(select_lines(cube,np.array([500,510,520]),[505],True),1.5)
        with self.assertRaises(ValueError):
            select_lines(cube,np.array([500,510,520]),[505],False)

    # 用人工数据检查三种训练策略都只在预留日期上评估。
    def test_transfer_uses_untouched_days(self):
        # Explicit numerical fixture; no test fixture is a reported experimental result.
        rng=np.random.default_rng(7)
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            labels=np.tile(["algae","quartz","PS"],8)
            days=np.repeat([f"d{i}" for i in range(8)],3)
            ids=np.array([f"p{i}" for i in range(len(labels))])
            cube=rng.normal(size=(len(labels),2,3))
            for domain in ("simulation","measurement"):
                save_dataset(p/(domain+".npz"),cube,[450,525],ids,ids,days,labels,domain)
            tr,te=partition(load_dataset(p/"measurement.npz"),["d7"])
            self.assertFalse(set(tr)&set(te))
            transfer(p/"simulation.npz",p/"measurement.npz",np.array([450.,525.]),["d7"],p)
            self.assertEqual({r["sample"] for r in read_rows(p/"predictions.csv")},set(ids[te]))
            self.assertEqual(len(read_rows(p/"metrics.csv")),3)


if __name__=="__main__":
    unittest.main()
