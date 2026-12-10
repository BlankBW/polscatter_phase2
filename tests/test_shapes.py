import tempfile
import unittest
from pathlib import Path

import numpy as np
from PIL import Image

from polscatter.data import ROOT, read_config, read_rows, write_rows
from polscatter.physics import indices,kernel
from polscatter.referencing import referenced_stokes,panel
from polscatter.shape_kernels import angular_nodes,annular_cross_sections,euler_samples,sphere,voxelize
from polscatter.shape_measurements import blank_statistics,reduce_shape_measurements
from polscatter.shape_observations import grouped_scores,observations,load_blanks


class ShapeTests(unittest.TestCase):
    def test_independent_blank_noise_is_separate_from_reference_drift(self):
        acquisitions=[dict(nm=525.,settings="a",qc="ok",label="blank",day=day,
                           direct_reference_I_dn=i,Tapp=t) for day,i,t in (("first",100.,1.),("second",110.,1.))]
        acquisitions.append(dict(nm=680.,settings="b",qc="ok",label="PS",day="first",direct_reference_I_dn=300.,Tapp=.85))
        noise,drift=blank_statistics(acquisitions,["Tapp"])
        self.assertEqual(noise[0]["Tapp_sd"],0)
        self.assertAlmostEqual(drift[0]["relative_reference_I_sd"],np.std([100.,110.],ddof=1)/105)
        self.assertTrue(np.isnan(noise[1]["Tapp_sd"]))
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"blanks.csv"
            rows=[dict(r,sample=r["day"]) for r in acquisitions]
            write_rows(path,rows[1:])
            self.assertEqual(load_blanks(path,["Tapp"]),{})
            write_rows(path,rows)
            self.assertEqual(load_blanks(path,["Tapp"]),{"Tapp":0.})

    def test_reference_and_weak_blank(self):
        ref=np.array([100.,30.,40.])
        np.testing.assert_allclose(referenced_stokes(ref,ref,.05),[1,1,0])
        np.testing.assert_allclose(referenced_stokes([50,-20,15],ref,.05),[.5,0,1])
        np.testing.assert_allclose(referenced_stokes([51,1,0],[100,0,0],.05),[.51,np.nan,np.nan],equal_nan=True)
        np.testing.assert_allclose(referenced_stokes(ref,ref,.05,background=ref),[0,0,0])
        # One unpolarized exposure cannot be hidden inside a polarized bracket average.
        raw=np.stack(([0.,0.,0.],[100.,0.,0.],ref,ref))
        np.testing.assert_allclose(panel(raw,[],.05),[1,np.nan,np.nan],equal_nan=True)

    def test_integrated_sphere_and_noise_free_blank(self):
        cfg=read_config(ROOT/"config/study.json")
        design=read_config(ROOT/"config/shapes.json")
        w=np.array([525.])
        medium,materials=indices(w,cfg)
        angles,rules=angular_nodes(design["ring_edges_water_deg"],[6])
        for name in ("PS",design["algal_group"]):
            ext,m=sphere(3.,.525/medium[0],materials[name][0],angles)
            rings=annular_cross_sections(angles,m,rules[0])
            old,_=kernel(3.,w,medium,materials[name],np.deg2rad(2),32,np.array([]),1.,0.)
            np.testing.assert_allclose(np.r_[ext,rings.sum(axis=0)],old[0,[0,2,3]],rtol=1e-9)
            signal=observations(np.r_[ext,rings.ravel()][None],0,design["camera_design"],None)
            np.testing.assert_allclose(signal[0],np.r_[1,1,0,np.zeros(9)],atol=1e-14)

    def test_same_fragment_and_nested_orientations(self):
        design=read_config(ROOT/"config/shapes.json")
        spec=next(s for s in design["templates"] if s["name"]=="shared_fragment")
        self.assertEqual(set(spec["labels"]),{"PS","quartz"})
        a,_=voxelize(spec,24,525,1)
        b,_=voxelize(spec,24,526,1)
        self.assertFalse(np.array_equal(a,b))
        np.testing.assert_array_equal(euler_samples(8,525),euler_samples(16,525)[:8])

    def test_grouped_shape_scores_use_disjoint_parents(self):
        meta,rows=[],[]
        templates=(("algae","sphere"),("quartz","sphere"),("PS","sphere"),
                   ("quartz","shared_fragment"),("PS","shared_fragment"),("PS","flake"))
        for parent in range(3):
            for k,(label,shape) in enumerate(templates):
                for rep in (0,1):
                    meta.append(dict(parent=str(parent),shape=shape,label=label,replicate=rep))
                    rows.append([[k+0.01*rep,parent/10,0.5,k/10]])
        scores,pred=grouped_scores(np.asarray(rows),meta,["Tapp","parallel","perpendicular","ring_I"])
        self.assertEqual(len(scores),3*3*2*3)
        for item in pred:
            sample=meta[item["sample"]]
            self.assertEqual(sample["parent"],item["held_parent"])
            self.assertEqual(sample["replicate"],1)
            if item["shape_subset"]!="all":
                self.assertEqual(sample["shape"],item["shape_subset"])

    def test_tiff_panel_matches_clean_reference(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            design=read_config(ROOT/"config/shapes.json")
            cfg=read_config(ROOT/"config/camera.json")
            cfg.update(roi_xywh=[0,0,40,40],qc_roi_xywh=[0,0,40,40],center_xy_px=[19.5,19.5],
                       ring_edges_water_deg=design["ring_edges_water_deg"],ring_radii_px=[0,2,5,10,19],
                       blocked_to_direct_scale=1,min_frames=2)
            row=dict(sample_id="water",group_id="prep",day="2026-12-09",settings_id="synthetic",label="blank",wavelength_nm=525)
            for geom in ("direct","blocked"):
                for role in ("dark","blank_before","sample","blank_after"):
                    stem=f"{geom}_{role}_"
                    row[geom+"_"+role+"_glob"]=stem+"*.tiff"
                    cell=[3]*4 if role=="dark" else ([75,35,35,20] if geom=="direct" else [7,5,5,4])
                    for i in range(2):
                        Image.fromarray(np.tile(np.array(cell,dtype="uint8").reshape(2,2),(20,20))).save(root/f"{stem}{i}.tiff")
            write_rows(root/"acq.csv",[row])
            reduce_shape_measurements(root/"acq.csv",cfg,design,root)
            with np.load(root/"referenced.npz") as data:
                np.testing.assert_allclose(data["X"][0,0],np.r_[1,1,0,np.zeros(9)],atol=1e-14)
            self.assertEqual(read_rows(root/"measurements.csv")[0]["qc"],"ok")
            # Add four DN per analyser only to the middle annulus of the blocked sample.
            yy,xx=np.ogrid[:40:2,:40:2]
            r2=(yy+.5-19.5)**2+(xx+.5-19.5)**2
            middle=(r2>=25)&(r2<100)
            pixels=np.tile(np.array([7,5,5,4],dtype="uint8").reshape(2,2),(20,20))
            pixels+=4*np.repeat(np.repeat(middle,2,axis=0),2,axis=1).astype("uint8")
            row["blocked_sample_glob"]="annulus_sample_*.tiff"
            row.update(label="PS",shape="flake",material_batch="synthetic-PS")
            for i in range(2):
                Image.fromarray(pixels).save(root/f"annulus_sample_{i}.tiff")
            write_rows(root/"acq.csv",[row])
            cfg["blocked_to_direct_scale"]=2.
            reduce_shape_measurements(root/"acq.csv",cfg,design,root)
            with np.load(root/"referenced.npz") as data:
                result=data["X"][0,0]
                self.assertEqual(data["split_role"].tolist(),["blind_morphology"])
            ref_per_cell=(75+35+35+20)/2-6
            expected=2*8*middle.sum()/(ref_per_cell*(r2<19**2).sum())
            np.testing.assert_allclose(result[3:],np.r_[0,0,0,expected,0,0,0,0,0],atol=1e-14)

