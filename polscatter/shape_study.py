"""Paired shape simulations and independent mesh, orientation and aperture checks."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
from importlib.metadata import version

from .data import ROOT, read_config, write_json, write_rows
from .physics import indices
from .shape_kernels import adda, angular_nodes, annular_cross_sections, euler_samples, sphere, tmatrix, voxelize


def shape_provenance(case,default_orientations=None):
    shape,label=case["shape"],case["label"]
    surface={"sphere":"smooth","oblate_control":"smooth","rod":"smooth","disc":"smooth",
             "rounded_grain":"rounded with small planar facets","shared_fragment":"angular planar facets",
             "flake":"angular planar facets"}[shape]
    sources={"quartz":"10.1029/2007JC004403 | 10.1029/2010JD014389",
             "PS":"10.3389/fmars.2021.739683 | 10.1002/lol2.10387",
             "algae":"10.1016/j.jqsrt.2004.05.031"}[label]
    x,y,z=case["dimensions_um"]
    return dict(parent=case["parent"],template=case["template"],label=label,shape=shape,
                geometry_role="computational control" if shape in ("sphere","oblate_control") else "shape proxy",
                surface=surface,equivalent_diameter_um=case["diameter_um"],extent_x_um=x,extent_y_um=y,
                thickness_z_um=z,x_over_y=x/y,x_over_z=x/z,shape_seed=case["shape_seed"],
                orientation=case["orientation"],orientation_count=case.get("orientation_count",default_orientations)
                if shape!="sphere" else None,solver=case["solver"],
                morphology_context_doi=sources,dimensions_source="design assumption")


def add_arguments(parser):
    parser.add_argument("--design",type=Path,default=ROOT/"config/shapes.json")
    parser.add_argument("--optics",type=Path,default=ROOT/"config/study.json")
    parser.add_argument("--mode",choices=("pilot","survey","paired-spectrum","spectrum"),default="pilot")
    parser.add_argument("--adda",type=Path,default=os.environ.get("ADDA_EXE",ROOT/".cache/shape-solver/adda-1.4.0/win64/adda.exe"))
    parser.add_argument("--tm-python",type=Path,default=os.environ.get("TMATRIX_PYTHON",sys.executable))
    parser.add_argument("--cache",type=Path,default=ROOT/".cache/shape-kernels")
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--pilot",type=Path,help="Accepted 525 nm pilot directory for spectrum mode")
    parser.add_argument("--survey",type=Path,help="Spectral survey to verify in paired-spectrum mode")
    parser.add_argument("--measured-blanks",type=Path,help="Independent matched calibration blanks, see docs/SHAPES.md")


def design_id(cfg,optics):
    return hashlib.sha256(json.dumps([cfg,optics],sort_keys=True).encode()).hexdigest()


def summarize(ext,matrix,theta,rule):
    rings = annular_cross_sections(theta,matrix,rule)
    if (not np.isfinite(ext) or ext<=0 or not np.isfinite(rings).all()
            or (rings[:,0]<=0).any() or (abs(rings[:,1])>rings[:,0]*(1+1e-7)).any()):
        raise ValueError("Nonphysical extinction or annular linear-response kernel")
    return np.r_[ext,rings.ravel()]


def solve_case(label, template, parent, diameter, wave, material, medium, cfg, args, pilot, orientations=None):
    theta,rules = angular_nodes(cfg["ring_edges_water_deg"],cfg["quadrature_orders"])
    geom = template["geometry"]
    orient = orientations if orientations is not None else euler_samples(cfg["orientations"][-1],cfg["seed"]+parent)
    shape_seed = cfg["seed"]+parent
    wavelength = wave/(1000*medium)
    analytic = geom=="sphere"
    if analytic:
        ext,matrix = sphere(diameter,wavelength,material,theta)
        best = summarize(ext,matrix,theta,rules[-1])
        estimates = {"angle":summarize(ext,matrix,theta,rules[0])}
        solver_version = "scattnlay "+version("scattnlay")
    elif geom=="spheroid":
        ratio = template["axes"][0]/template["axes"][2]
        ext,matrix,tm_version = tmatrix(args.tm_python,diameter,wavelength,material[0],ratio,theta,orient)
        k = cfg["orientations"][0]
        estimates = {"orientation":summarize(ext[:k].mean(),matrix[:k].mean(axis=0),theta,rules[-1])}
        ext, matrix = ext.mean(),matrix.mean(axis=0)
        best = summarize(ext,matrix,theta,rules[-1])
        estimates["angle"] = summarize(ext,matrix,theta,rules[0])
        solver_version = "pytmatrix "+tm_version
    else:
        estimates = {}
        grids = cfg["voxel_grids"] if pilot else cfg["voxel_grids"][-1:]
        for grid in grids:
            coords,domains = voxelize(template,grid,shape_seed,len(material))
            ext,matrix = adda(args.adda,args.cache,diameter,wavelength,material,theta,orient,
                              coords,domains,args.workers,args.adda_hash)
            if grid!=grids[-1]:
                estimates["mesh"] = summarize(ext.mean(),matrix.mean(axis=0),theta,rules[-1])
        k = cfg["orientations"][0]
        estimates["orientation"] = summarize(ext[:k].mean(),matrix[:k].mean(axis=0),theta,rules[-1])
        ext,matrix = ext.mean(),matrix.mean(axis=0)
        best = summarize(ext,matrix,theta,rules[-1])
        estimates["angle"] = summarize(ext,matrix,theta,rules[0])
        solver_version = args.adda_version
    if pilot and analytic:
        grid = cfg["voxel_grids"][-1]
        coords,domains = voxelize(template,grid,shape_seed,len(material))
        ed,md = adda(args.adda,args.cache,diameter,wavelength,material,theta,orient[:1],coords,domains,
                     args.workers,args.adda_hash)
        estimates["DDA_sphere"] = summarize(ed[0],md[0],theta,rules[-1])
        if len(material)==1:
            et,mt,_ = tmatrix(args.tm_python,diameter,wavelength,material[0],1.,theta,orient[:1])
            estimates["Tmatrix_sphere"] = summarize(et[0],mt[0],theta,rules[-1])
    return best, estimates, theta, matrix, solver_version


def run(args,out):
    cfg, optics = read_config(args.design),read_config(args.optics)
    args.adda,args.cache,args.tm_python = args.adda.resolve(),args.cache.resolve(),args.tm_python.resolve()
    if args.workers<1 or not args.adda.is_file() or not args.tm_python.is_file():
        raise ValueError("Supply a working ADDA executable and Python with PyTMatrix via --adda and --tm-python.")
    args.adda_hash = hashlib.sha256(args.adda.read_bytes()).hexdigest()
    args.adda_version = subprocess.check_output([str(args.adda),"-V"],text=True).splitlines()[0]
    pilot = args.mode=="pilot"
    survey = args.mode=="survey"
    if not pilot:
        if not args.pilot:
            raise ValueError("Spectrum mode needs a matching accepted pilot via --pilot.")
        prior = read_config(args.pilot/"acceptance.json")
        stored = read_config(args.pilot/"design.json")
        physical_keys = ("templates","seed","pilot_diameter_um","ring_edges_water_deg","algal_group","column_per_um2","camera_design")
        same = stored["optics"]==optics and all(stored["shapes"][k]==cfg[k] for k in physical_keys)
        if prior.get("mode")!="pilot" or not same or prior["adda_sha256"]!=args.adda_hash:
            raise ValueError("Use a 525 nm pilot with the same physical design and ADDA binary.")
        if not survey and (not prior["passed"] or prior["design_id"]!=design_id(cfg,optics)):
            raise ValueError("Pilot has unresolved convergence checks or different design/solver.")
    if args.mode=="paired-spectrum":
        from .shape_report import direct_fragment_spectrum
        direct_fragment_spectrum(cfg,optics,args,out)
        return
    start,stop,step = cfg["spectrum_nm"]
    waves = np.array([525.]) if pilot else np.unique(np.r_[np.arange(start,stop,step),stop,525.])
    diameters = [cfg["pilot_diameter_um"]] if pilot else cfg["parent_diameters_um"]
    anchors = np.array(cfg["survey_anchors_nm"],float)
    holdout_nm = np.array(cfg["survey_validation_nm"],float)
    solve_waves = np.union1d(anchors,holdout_nm) if survey else waves
    if survey and (anchors[0]!=waves[0] or anchors[-1]!=waves[-1] or len(np.intersect1d(anchors,holdout_nm))):
        raise ValueError("Interpolation anchors must span the grid and exclude validation wavelengths.")
    medium,materials = indices(solve_waves,optics)
    level = {**cfg,"voxel_grids":[cfg["survey_voxel_grid"]],"orientations":[cfg["survey_orientations"]//2,cfg["survey_orientations"]]} if survey else cfg
    cases, checks, kernels, variants, matrices = [], [], [], [], []
    for parent,diameter in enumerate(diameters):
        for template in cfg["templates"]:
            for label in template["labels"]:
                name = template["name"]
                case_level = level
                if not survey and name in cfg.get("shape_grid_overrides",{}):
                    case_level = {**level,"voxel_grids":cfg["shape_grid_overrides"][name]}
                print(f"parent {parent}, {diameter:g} um, {name}, {label}",flush=True)
                mat_key = cfg["algal_group"] if label=="algae" else label
                meta = dict(parent=f"parent-{parent:03}",template=f"{parent:03}-{name}",shape=name,
                            label=label,material=mat_key,diameter_um=diameter,axes=template["axes"],
                            orientation="isotropic",shape_seed=cfg["seed"]+parent)
                series,errors,angular = [],[],[]
                for j,wave in enumerate(solve_waves):
                    best,other,theta,matrix,solver = solve_case(label,template,parent,diameter,wave,
                                            materials[mat_key][j],medium[j],case_level,args,not survey)
                    series.append(best)
                    angular.append(matrix)
                    errors.append(other)
                    for kind,estimate in other.items():
                        rings = best[1:].reshape(-1,2)
                        check = estimate[1:].reshape(-1,2)
                        intensity_error = np.max(abs(check[:,0]/rings[:,0]-1))
                        retention_error = np.max(abs(check[:,1]/check[:,0]-rings[:,1]/rings[:,0]))
                        ext_error = abs(estimate[0]/best[0]-1)
                        passed = max(intensity_error,ext_error)<=cfg["accept_relative_intensity"] and retention_error<=cfg["accept_absolute_retention"]
                        checks.append(dict(parent=parent,shape=name,label=label,nm=wave,comparison=kind,
                              relative_I_error=intensity_error,relative_Cext_error=ext_error,
                              absolute_retention_error=retention_error,passed=bool(passed)))
                meta["solver"] = solver
                meta["finest_voxel_grid"] = case_level["voxel_grids"][-1] if template["geometry"] not in ("sphere","spheroid") else None
                meta["orientation_count"] = case_level["orientations"][-1] if template["geometry"]!="sphere" else None
                # Physical dimensions from the occupied volume-equivalent finest geometry.
                if template["geometry"] in ("rounded","faceted","coated_ellipsoid"):
                    xyz,domains = voxelize(template,case_level["voxel_grids"][-1],cfg["seed"]+parent,len(materials[mat_key][0]))
                    spacing = (np.pi*diameter**3/(6*len(xyz)))**(1/3)
                    dims = (np.ptp(xyz,axis=0)+1)*spacing
                    meta["core_volume_fraction"] = float(np.mean(domains==1)) if label=="algae" else None
                else:
                    axes = np.asarray(template["axes"])
                    dims = diameter*axes/np.prod(axes)**(1/3)
                meta["dimensions_um"] = dims.tolist()
                cases.append(meta)
                kernels.append(series)
                variants.append(errors)
                matrices.append(angular)
    write_json(out/"cases.json",cases)
    write_rows(out/"shape_provenance.csv",[shape_provenance(case) for case in cases])
    write_json(out/"design.json",dict(shapes=cfg,optics=optics))
    if pilot:
        comparison_names=sorted({name for group in variants for name in group[0]})
        refined={name:np.asarray([group[0].get(name,np.full_like(kernels[0][0],np.nan)) for group in variants])
                 for name in comparison_names}
        np.savez_compressed(out/"refinement_kernels.npz",**refined)
    write_rows(out/"convergence.csv",checks)
    kernels = np.array(kernels)
    if survey:
        from scipy.interpolate import interp1d
        lookup = interp1d(anchors,kernels[:,np.searchsorted(solve_waves,anchors)],axis=1)
        predicted = lookup(holdout_nm)
        truth = kernels[:,np.searchsorted(solve_waves,holdout_nm)]
        interpolation = []
        for i,case in enumerate(cases):
            for j,w in enumerate(holdout_nm):
                fine = truth[i,j,1:].reshape(-1,2)
                approx = predicted[i,j,1:].reshape(-1,2)
                interpolation.append(dict(parent=case["parent"],label=case["label"],shape=case["shape"],nm=w,
                    relative_Cext_error=abs(predicted[i,j,0]/truth[i,j,0]-1),
                    relative_I_error=max(abs(approx[:,0]/fine[:,0]-1)),
                    absolute_retention_error=max(abs(approx[:,1]/approx[:,0]-fine[:,1]/fine[:,0]))))
        write_rows(out/"spectral_interpolation_check.csv",interpolation)
        kernels = lookup(waves)
    passed = all(row["passed"] for row in checks) and not survey
    write_json(out/"acceptance.json",dict(passed=passed,mode=args.mode,design_id=design_id(cfg,optics),
               adda_sha256=args.adda_hash,checks=len(checks),failed=sum(not r["passed"] for r in checks)))
    np.savez_compressed(out/"mueller.npz",nm=solve_waves,kernel_nm=waves,theta_water_deg=theta,IQU_mueller_um2_sr=matrices,
                        kernels_um2=kernels,ring_edges_deg=cfg["ring_edges_water_deg"])
    from .shape_observations import deliver
    deliver(out,cfg,cases,waves,kernels,variants,pilot,passed,args.measured_blanks)

