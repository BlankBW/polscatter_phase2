"""Reproduce the 525 nm observations and audit a spectral survey against independent calculations."""
from pathlib import Path
import hashlib
import numpy as np
from .data import read_config,write_json,write_rows,read_rows
from .physics import indices
from .shape_kernels import sphere,angular_nodes,annular_cross_sections
from .shape_observations import deliver,grouped_scores


def kernel_difference(reference,estimate):
    rings=reference[...,1:].reshape(*reference.shape[:-1],-1,2)
    comp=estimate[...,1:].reshape(*estimate.shape[:-1],-1,2)
    return np.stack((abs(estimate[...,0]/reference[...,0]-1),
                     np.max(abs(comp[...,0]/rings[...,0]-1),axis=-1),
                     np.max(abs(comp[...,1]/comp[...,0]-rings[...,1]/rings[...,0]),axis=-1)),axis=-1)


def direct_fragment_spectrum(cfg,optics,args,out):
    """Isolate spectral interpolation error by holding the geometry and solver resolution fixed."""
    from concurrent.futures import ThreadPoolExecutor
    from copy import copy
    from threadpoolctl import threadpool_limits
    from .shape_study import solve_case
    from .shape_kernels import euler_samples
    from .shape_observations import observations,channel_names
    if args.survey is None:
        raise ValueError("Supply the spectral survey to audit with --survey.")
    survey_design=read_config(args.survey/"design.json")
    settings=survey_design["shapes"]
    if survey_design["optics"]!=optics or any(settings[k]!=cfg[k] for k in (
            "seed","templates","ring_edges_water_deg","pilot_diameter_um","parent_diameters_um","quadrature_orders")):
        raise ValueError("The paired benchmark requires identical geometries, parent diameters and optics.")
    if read_config(args.survey/"acceptance.json")["adda_sha256"]!=args.adda_hash:
        raise ValueError("Use the same DDA binary for the interpolation comparison.")
    coarse={**cfg,"voxel_grids":[settings["survey_voxel_grid"]],
            "orientations":[settings["survey_orientations"]//2,settings["survey_orientations"]]}
    template=next(t for t in cfg["templates"] if t["name"]=="shared_fragment")
    cases=read_config(args.survey/"cases.json")
    with np.load(args.survey/"mueller.npz") as survey:
        nm=survey["kernel_nm"]
        model=survey["kernels_um2"]
        check_nm=survey["nm"]
        check_matrices=survey["IQU_mueller_um2_sr"]
    medium,materials=indices(nm,optics)
    labels=("quartz","PS")
    single=copy(args)
    single.workers=1
    d=cfg["parent_diameters_um"][0]
    orientations=euler_samples(coarse["orientations"][-1],cfg["seed"])
    def solve(task):
        label,j=task
        return solve_case(label,template,0,d,nm[j],materials[label][j],medium[j],coarse,single,False,orientations)
    tasks=[(label,j) for label in labels for j in range(len(nm))]
    results=[]
    with threadpool_limits(limits=1),ThreadPoolExecutor(max_workers=args.workers) as pool:
        for i,result in enumerate(pool.map(solve,tasks),1):
            results.append(result)
            if i%100==0:
                print(f"Direct fragment spectra: {i}/{len(tasks)}",flush=True)
    kernels=np.asarray([r[0] for r in results]).reshape(2,len(nm),-1)
    matrices=np.asarray([r[3] for r in results])
    matrices=matrices.reshape(2,len(nm),*matrices.shape[1:])
    np.savez_compressed(out/"paired_direct.npz",labels=labels,nm=nm,kernels_um2=kernels,
                        theta_water_deg=results[0][2],IQU_mueller_um2_sr=matrices)
    rows=[]
    for i,label in enumerate(labels):
        src=next(j for j,c in enumerate(cases) if c["parent"]=="parent-000" and c["shape"]=="shared_fragment" and c["label"]==label)
        np.testing.assert_array_equal(nm[np.searchsorted(nm,check_nm)],check_nm)
        np.testing.assert_allclose(matrices[i,np.searchsorted(nm,check_nm)],check_matrices[src],rtol=1e-9,atol=1e-10)
        delta=kernel_difference(kernels[i],model[src])
        for w,err in zip(nm,delta):
            rows.append(dict(label=label,nm=w,relative_Cext_error=err[0],relative_I_error=err[1],absolute_retention_error=err[2]))
    write_rows(out/"interpolation_error.csv",rows)
    channels=channel_names(cfg["ring_edges_water_deg"])
    records=[]
    for column in cfg["column_per_um2"]:
        a,b=[observations(k,column,cfg["camera_design"],None) for k in kernels]
        for j,w in enumerate(nm):
            records.append(dict(nm=w,column_per_um2=column,**dict(zip(channels,a[j]-b[j]))))
    write_rows(out/"direct_quartz_minus_PS.csv",records)
    write_json(out/"run.json",dict(template="000-shared_fragment",diameter_um=d,
        wavelength_count=len(nm),verified_mueller_wavelengths_nm=check_nm.tolist(),
        spectrum="direct DDA at each wavelength",solver=args.adda_version,
        adda_sha256=args.adda_hash,voxel_grid=coarse["voxel_grids"][-1],orientations=coarse["orientations"][-1],
        pilot_design_id=read_config(args.pilot/"acceptance.json")["design_id"],
        survey_design_id=read_config(args.survey/"acceptance.json")["design_id"],
        pilot=str(args.pilot.resolve()),survey=str(args.survey.resolve()),role="spectral interpolation benchmark at survey resolution"))


def observe_fragment_pair(cfg,source,out):
    """Reacquire the same directly solved fragment with each material and the shared reference protocol."""
    from .shape_observations import channel_names,observations
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    run=read_config(source/"run.json")
    if run["diameter_um"]!=cfg["pilot_diameter_um"] or run["template"]!="000-shared_fragment":
        raise ValueError("Expected the matched pilot fragment.")
    with np.load(source/"paired_direct.npz") as data:
        nm,labels,kernels=data["nm"],data["labels"],data["kernels_um2"]
    if list(labels)!=["quartz","PS"]:
        raise ValueError("Expected matched quartz and PS.")
    camera=cfg["camera_design"]
    columns=cfg["column_per_um2"]
    channels=channel_names(cfg["ring_edges_water_deg"])
    feature=np.array([[[observations(kernel,col,camera,np.random.default_rng([cfg["seed"],101,i,j,r]) if r else None)
                        for r in range(camera["noise_replicates"]+1)] for j,col in enumerate(columns)]
                      for i,kernel in enumerate(kernels)])
    np.savez_compressed(out/"direct_fragment_referenced.npz",X=feature,labels=labels,nm=nm,
                        column_per_um2=columns,replicate=np.arange(feature.shape[2]),
                        channels=channels,schema="shape-reference-v1",template=run["template"])
    mid=len(columns)//2
    diff=feature[0,mid]-feature[1,mid]
    fig,axes=plt.subplots(2,1,figsize=(9,6.3),sharex=True)
    for ax,suffix,name in zip(axes,("_I","_Q"),("Net intensity","Net parallel polarization")):
        for c,ch in enumerate(channels):
            if not ch.endswith(suffix):
                continue
            _,lo,hi,_=ch.split("_")
            line,=ax.plot(nm,diff[0,:,c],linewidth=1.4,label=f"{lo}–{hi}°")
            sd=np.std(diff[1:,:,c],axis=0,ddof=1)
            ax.fill_between(nm,diff[0,:,c]-sd,diff[0,:,c]+sd,color=line.get_color(),alpha=.14)
        ax.axhline(0,color="0.4",linewidth=.6)
        ax.set_ylabel(name+" difference")
    axes[0].legend(ncol=3,title="Water scattering angle")
    axes[1].set_xlabel("Wavelength (nm)")
    fig.suptitle(f"Quartz minus PS  |  identical {run['diameter_um']:g} µm fragment, N = {columns[mid]:g} µm⁻²")
    fig.text(.5,.012,"Direct DDA at survey resolution. Shading: ±1 SD of simulated referenced acquisitions.",ha="center")
    fig.tight_layout(rect=(0,.04,1,.96))
    fig.savefig(out/"direct_fragment_contrast.png",dpi=160)
    plt.close(fig)


def report(pilot,survey,out,blank_path=None,paired_direct=None):
    from .shape_study import shape_provenance
    accepted=read_config(pilot/"acceptance.json")
    if accepted["mode"]!="pilot":
        raise ValueError("Expected a 525 nm pilot.")
    design=read_config(pilot/"design.json")
    cfg=design["shapes"]
    cases=read_config(pilot/"cases.json")
    evidence_cases=read_config(survey/"cases.json") if survey else cases
    repeat=read_config(survey/"design.json")["shapes"]["survey_orientations"] if survey else cfg["orientations"][-1]
    write_rows(out/"shape_provenance.csv",[shape_provenance(case,repeat) for case in evidence_cases])
    with np.load(pilot/"mueller.npz") as archive:
        wave=archive["nm"]
        kernel=archive["kernels_um2"]
    with np.load(pilot/"refinement_kernels.npz") as archive:
        variants=[[{key:archive[key][i] for key in archive.files if np.isfinite(archive[key][i]).all()}]
                  for i in range(len(cases))]
    deliver(out,cfg,cases,wave,kernel,variants,True,accepted["passed"],blank_path)
    inputs={"pilot":str(pilot.resolve()),"pilot_design_id":accepted["design_id"],
            "pilot_kernel_sha256":hashlib.sha256((pilot/"mueller.npz").read_bytes()).hexdigest()}
    if blank_path:
        inputs["measured_blank_source"]=str(blank_path.resolve())
        inputs["measured_blank_sha256"]=hashlib.sha256(blank_path.read_bytes()).hexdigest()
    if paired_direct:
        source_run=read_config(paired_direct/"run.json")
        design_id=source_run.get("pilot_design_id")
        if not design_id:
            design_id=read_config(Path(source_run["pilot"])/"acceptance.json")["design_id"]
        if design_id!=accepted["design_id"] or source_run["adda_sha256"]!=accepted["adda_sha256"]:
            raise ValueError("The direct spectra and 525 nm reference use different physical inputs.")
        observe_fragment_pair(cfg,paired_direct,out)
        inputs["paired_kernel_sha256"]=hashlib.sha256((paired_direct/"paired_direct.npz").read_bytes()).hexdigest()
    if survey:
        inputs["survey"]=str(survey.resolve())
        inputs["survey_kernel_sha256"]=hashlib.sha256((survey/"mueller.npz").read_bytes()).hexdigest()
        audit_spectrum(design,cases,kernel,survey,out)
    write_json(out/"inputs.json",inputs)


def audit_spectrum(design,pilot_cases,pilot_kernels,survey,out):
    cfg=design["shapes"]
    survey_design=read_config(survey/"design.json")
    for key in ("seed","templates","algal_group","ring_edges_water_deg","pilot_diameter_um","column_per_um2"):
        if cfg[key]!=survey_design["shapes"][key]:
            raise ValueError("Pilot and spectral geometries differ.")
    if design["optics"]!=survey_design["optics"]:
        raise ValueError("Different material optics.")
    cases=read_config(survey/"cases.json")
    with np.load(survey/"mueller.npz") as spectral:
        nm=spectral["kernel_nm"]
        kernels=spectral["kernels_um2"]
    ix=np.flatnonzero(nm==525).item()
    paired=[]
    for i,c in enumerate(pilot_cases):
        j=next(j for j,s in enumerate(cases) if all(c[k]==s[k] for k in ("template","label","diameter_um")))
        delta=kernel_difference(pilot_kernels[i,0],kernels[j,ix])
        paired.append(dict(template=c["template"],label=c["label"],relative_Cext_error=delta[0],
                           relative_I_error=delta[1],absolute_retention_error=delta[2]))
    write_rows(out/"survey_against_refined_525.csv",paired)
    medium,materials=indices(nm,design["optics"])
    theta,rules=angular_nodes(cfg["ring_edges_water_deg"],cfg["quadrature_orders"])
    exact,ids,comparison=[],[],[]
    for i,c in enumerate(cases):
        if c["shape"]!="sphere":
            continue
        values=[]
        for j,w in enumerate(nm):
            ext,mat=sphere(c["diameter_um"],w/(1000*medium[j]),materials[c["material"]][j],theta)
            rings=annular_cross_sections(theta,mat,rules[-1])
            values.append(np.r_[ext,rings.ravel()])
        exact.append(values)
        ids.append(i)
        delta=kernel_difference(np.asarray(values),kernels[i])
        for w,err in zip(nm,delta):
            comparison.append(dict(parent=c["parent"],label=c["label"],nm=w,relative_Cext_error=err[0],
                                   relative_I_error=err[1],absolute_retention_error=err[2]))
    np.savez_compressed(out/"direct_sphere_spectra.npz",nm=nm,case_index=ids,kernels_um2=exact)
    write_rows(out/"direct_sphere_spectral_check.csv",comparison)
    samples=read_rows(survey/"samples.csv")
    for row in samples:
        row["replicate"]=int(row["replicate"])
    with np.load(survey/"referenced.npz",allow_pickle=False) as data:
        if len(samples)!=len(data["X"]) or not np.array_equal([r["parent"] for r in samples],data["parent"]):
            raise ValueError("Sample metadata and feature panel differ")
        scores,guesses=grouped_scores(data["X"],samples,data["channels"])
    write_rows(out/"exploratory_verified_scores.csv",scores)
    write_rows(out/"exploratory_verified_predictions.csv",guesses)
    groups=sorted(set(r["held_parent"] for r in scores))
    summary=[]
    for arm in dict.fromkeys(r["arm"] for r in scores):
        for aug in (False,True):
            for subset in ("all","shared_fragment","flake"):
                rows=[r for r in scores if r["arm"]==arm and r["augmented"]==aug and r["shape_subset"]==subset]
                metric="macro_F1" if subset=="all" else "accuracy"
                vals=np.array([float(r[metric]) for r in rows])
                if len(rows)!=len(groups):
                    raise ValueError("Missing outer fold")
                summary.append(dict(arm=arm,augmented=aug,shape_subset=subset,metric=metric,
                                    independent_parents=len(vals),mean=vals.mean(),min=vals.min(),max=vals.max()))
    write_rows(out/"grouped_summary.csv",summary)

