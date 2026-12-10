"""Observe simulated suspensions in camera space; only referenced values enter classifiers."""
import numpy as np
from .data import read_rows,write_rows
from .referencing import panel


def detector(stokes,cfg,rng):
    i,q,u = np.moveaxis(stokes,-1,0)
    phase = np.stack((i+q,i+u,i-q,i-u),axis=-1)/2
    if phase.min() < -1e-9:
        raise ValueError("Optical model produced negative analyser intensity")
    if rng is None:
        return stokes
    # Simulate independent pixel/frame readings before digitization and saturation.
    n = cfg["averaged_pixels_frames"]
    charge = np.maximum(phase,0)*cfg["electrons_per_unit"]
    e = rng.poisson(charge[...,None],size=(*charge.shape,n)).astype(float)
    e += rng.normal(0,cfg["read_sd_e"],e.shape)
    dn = np.rint(e/cfg["electrons_per_dn"]+cfg["bias_dn"])
    upper = 2**cfg["bit_depth"]-1
    invalid = np.any(dn>=upper,axis=(-1,-2))
    a,b,c,d = np.moveaxis(np.clip(dn,0,upper).mean(axis=-1),-1,0)
    out = np.stack(((a+b+c+d)/2,a-c,b-d),axis=-1)
    out[invalid] = np.nan
    return out


def observations(kernel,column,cfg,rng):
    wave_count = len(kernel)
    extinction,rings = kernel[:,0],kernel[:,1:].reshape(wave_count,-1,2)
    if np.max(column*extinction)>0.2:
        raise ValueError("Single-scattering optical depth exceeds study envelope")
    a = np.deg2rad(2*cfg["incident_aolp_deg"])
    q,u = cfg["incident_dolp"]*np.array([np.cos(a),np.sin(a)])
    incident = np.broadcast_to([1.,q,u],(wave_count,3))
    direct = np.exp(-column*extinction)
    # Per-ring Stokes are sums per unit incident flux.
    light = np.stack((rings[:,:,0],q*rings[:,:,1],u*rings[:,:,1]),axis=-1)
    light *= column*direct[:,None,None]
    total = incident*direct[:,None]+light.sum(axis=1)
    dark = np.zeros_like(total)
    def source_power():
        if rng is not None:
            common = rng.normal(0,cfg["between_sequence_power_sd"])
            return 1+common+rng.normal(0,cfg["within_sequence_power_sd"],3)
        return np.ones(3)
    def expose(sample,blank,power):
        raw = np.stack([dark,blank,sample,blank],axis=1)
        raw[:,1:,:] *= power[None,:,None]
        return detector(raw,cfg,rng)
    direct_raw = expose(total,incident,source_power())
    background = np.broadcast_to([cfg["blocked_background"],0,0],incident.shape)
    # All annuli are extracted from the same blocked image sequence.
    blocked_power = source_power()
    blocked = [expose(light[:,ring]+background,background,blocked_power) for ring in range(1,light.shape[1])]
    return panel(direct_raw,blocked,cfg["min_reference_dolp"])


def channel_names(edges):
    channels = ["Tapp","parallel","perpendicular"]
    for lo,hi in zip(edges[1:-1],edges[2:]):
        channels += [f"ring_{lo:g}_{hi:g}_{c}" for c in ("I","Q","U")]
    return channels


def grouped_scores(features,meta,channels):
    import warnings
    from sklearn.exceptions import ConvergenceWarning
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC
    from sklearn.metrics import f1_score
    from threadpoolctl import threadpool_limits
    parents = np.array([m["parent"] for m in meta])
    labels = np.array([m["label"] for m in meta])
    reps = np.array([m["replicate"] for m in meta])
    shapes = np.array([m["shape"] for m in meta])
    # Each template realization belongs exclusively to its parent scene.
    if len(np.unique(parents))<2:
        raise ValueError("At least two independent parents required")
    scores, predictions = [], []
    for group in np.unique(parents):
        for arm,idx in (("T",[0]),("T+rings",[0]+[i for i,c in enumerate(channels) if c.endswith("_I")]),
                        ("T+rings+polarization",list(range(len(channels))))):
            x = features[:,:,idx].reshape(len(features),-1)
            # Exact symmetry zeros can acquire floating-point roundoff on rotating Stokes axes.
            x = np.where(abs(x)<64*np.finfo(float).eps,0.0,x)
            valid = np.isfinite(x).all(axis=1)
            for augment in (False,True):
                train = (parents!=group)&valid & ((reps==0)|augment)
                test = (parents==group)&valid&(reps>0)
                if len(set(labels[train]))!=3 or len(set(labels[test]))!=3:
                    raise ValueError("QC leaves insufficient classes in the feature panel")
                # For the fragment-only challenge also remove that complete shape family from training.
                for subset in ("all","shared_fragment","flake"):
                    mask = train if subset=="all" else train & (shapes!=subset)
                    take = np.ones(test.sum(),bool) if subset=="all" else np.array([m["shape"]==subset for m,s in zip(meta,test) if s])
                    if not take.any():
                        continue
                    # The linear Gram matrix avoids optimizing thousands of nearly collinear spectral coordinates.
                    scaler=StandardScaler()
                    xtrain=scaler.fit_transform(x[mask])
                    xtest=scaler.transform(x[test][take])
                    with threadpool_limits(limits=2),warnings.catch_warnings():
                        warnings.simplefilter("error",ConvergenceWarning)
                        model=SVC(C=1,kernel="precomputed",tol=1e-3)
                        model.fit(xtrain @ xtrain.T,labels[mask])
                        pred=model.predict(xtest @ xtrain.T)
                    truth = labels[test][take]
                    for idx_test,guess in zip(np.flatnonzero(test)[take],pred):
                        predictions.append(dict(held_parent=group,arm=arm,augmented=augment,
                            shape_subset=subset,sample=int(idx_test),true=labels[idx_test],predicted=guess))
                    row = dict(held_parent=group,arm=arm,augmented=augment,shape_subset=subset,
                               train_rows=int(mask.sum()),train_parents=len(set(parents[mask])),
                               estimator="linear C-SVC (one versus one)",solver_iterations=int(max(model.n_iter_)),
                               test_rows=int(take.sum()),accuracy=float(np.mean(truth==pred)),
                               macro_F1=f1_score(truth,pred,average="macro",labels=["algae","quartz","PS"],zero_division=0) if subset=="all" else "")
                    for lab in ("algae","quartz","PS"):
                        row["recall_"+lab] = np.mean(pred[truth==lab]==lab) if (truth==lab).any() else ""
                    scores.append(row)
    return scores,predictions


def deliver(out,cfg,cases,waves,kernels,variants,pilot,passed,blank_path):
    columns = cfg["column_per_um2"]
    channels = channel_names(cfg["ring_edges_water_deg"])
    noise = cfg["camera_design"]
    meta,features = [],[]
    for i,(case,kernel) in enumerate(zip(cases,kernels)):
        for j,column in enumerate(columns):
            for rep in range(noise["noise_replicates"]+1):
                rng = np.random.default_rng([cfg["seed"],i,j,rep]) if rep else None
                features.append(observations(kernel,column,noise,rng))
                meta.append(dict(**{k:case[k] for k in ("parent","template","shape","label")},column=column,
                                 replicate=rep,kind="design_noise" if rep else "ideal"))
    features = np.asarray(features)
    write_rows(out/"samples.csv",meta)
    np.savez_compressed(out/"referenced.npz",X=features,nm=waves,channels=channels,
                        sample=np.arange(len(meta)),parent=[m["parent"] for m in meta],
                        label=[m["label"] for m in meta],schema="shape-reference-v1")
    if not pilot:
        scores,predictions = grouped_scores(features,meta,channels)
        prefix = "" if passed else "exploratory_"
        write_rows(out/(prefix+"grouped_scores.csv"),scores)
        write_rows(out/(prefix+"predictions.csv"),predictions)
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colidx = len(columns)//2
    column = columns[colidx]
    measured = {} if blank_path is None else load_blanks(blank_path,channels)
    rows = []
    fig,axes = plt.subplots(2,3,figsize=(12,6.5),sharex=True)
    display={"oblate_control":"Oblate control","rounded_grain":"Rounded grain","shared_fragment":"Shared fragment",
             "flake":"Flake","rod":"Rod","disc":"Disc"}
    colours={"oblate_control":"#526985","rounded_grain":"#c17a27","shared_fragment":"#187f79",
             "flake":"#a14270","rod":"#4276ad","disc":"#bf7028"}
    blank_noise = np.array([observations(kernels[0],0,noise,np.random.default_rng([cfg["seed"],9999,i]))[0]
                           for i in range(64)])
    floor=3*np.std(blank_noise[:,3::3],axis=0,ddof=1)
    def select(row,quantity):
        if quantity=="I":
            return row[...,3::3]
        if quantity=="Q":
            return row[...,4::3]
        with np.errstate(divide="ignore",invalid="ignore"):
            return row[...,4::3]/row[...,3::3]
    for i,case in enumerate(cases):
        if case["shape"]=="sphere":
            continue
        ref = next(k for k,m in enumerate(cases) if m["label"]==case["label"] and m["shape"]=="sphere")
        n = noise["noise_replicates"]+1
        def obs(k):
            start = (k*len(columns)+colidx)*n
            return features[start:start+n,0]
        a,b = obs(i),obs(ref)
        bounds = []
        for k in (i,ref):
            fine = obs(k)[0]
            # The sphere itself is exact here. Cross-solver limits are reported separately.
            comparisons = [v for name,v in variants[k][0].items() if name in ("mesh","angle","orientation")]
            bounds.append([observations(v[None,:],column,noise,None)[0] for v in comparisons])
        for quantity in ("I","retention","Q"):
            diff=select(a[0],quantity)-select(b[0],quantity)
            noisy=select(a[1:],quantity)-select(b[1:],quantity)
            sd=np.std(noisy,axis=0,ddof=1)
            usable=np.ones(len(sd),bool)
            if quantity=="retention":
                # Ratios of net signals near zero have no meaningful noise band.
                usable=(select(a[0],"I")>floor)&(select(b[0],"I")>floor)
                usable &= np.all(select(a[1:],"I")>0,axis=0)&np.all(select(b[1:],"I")>0,axis=0)
                sd[~usable]=np.nan
            numerical=sum(np.max(abs(select(np.array(est),quantity)-select(raw[0],quantity)),axis=0)
                          for est,raw in zip(bounds,(a,b)))
            if quantity!="Q":
                ax=axes[int(quantity=="retention"),["quartz","PS","algae"].index(case["label"])]
                centers=np.arange(len(diff))
                colour=colours[case["shape"]]
                ax.plot(centers,diff,"o-",label=display[case["shape"]],color=colour)
                ax.fill_between(centers,diff-sd,diff+sd,color=colour,alpha=.12)
                ax.errorbar(centers,diff,yerr=numerical,fmt="none",color=colour,capsize=3)
                ax.scatter(centers[~usable],diff[~usable],color=colour,marker="x",s=66)
            for ring,design_sd in enumerate(sd):
                ind=3+ring*3+int(quantity!="I")
                key=channels[ind] if quantity!="retention" else channels[ind][:-1]+"retention"
                m_sd=measured.get(key,np.nan)
                if np.isfinite(m_sd) and quantity!="Q":
                    ax.errorbar([ring],[diff[ring]],yerr=[m_sd],color="black",fmt="none",capsize=5)
                rows.append(dict(label=case["label"],shape=case["shape"],reference="sphere",nm=525,
                                 column_per_um2=column,channel=key,shape_minus_sphere=diff[ring],
                                 numerical_change=numerical[ring],assumed_noise_sd=design_sd,noise_resolved=bool(usable[ring]),
                                 measured_blank_sd=m_sd))
    edges = cfg["ring_edges_water_deg"]
    for j,label in enumerate(("quartz","PS","algae")):
        axes[0,j].set_title(label)
        axes[0,j].legend(fontsize=8)
        axes[1,j].set_yscale("symlog",linthresh=5e-5)
        low,high=axes[1,j].get_ylim()
        ticks=[v for v in (-1,-.01,-.0001,0,.0001,.01,1) if low<=v<=high]
        axes[1,j].set_yticks(ticks,["0" if not v else f"{v:g}" for v in ticks])
        axes[1,j].set_xticks(range(len(edges)-2),[f"{lo:g}–{hi:g}°" for lo,hi in zip(edges[1:-1],edges[2:])])
        axes[1,j].set_xlabel("Water scattering angle")
    axes[0,0].set_ylabel("Net I difference / reference I")
    axes[1,0].set_ylabel("Difference in parallel retention\n(symmetric log scale)")
    fig.suptitle(f"525 nm  |  shape minus equal-volume sphere  |  D = {cfg['pilot_diameter_um']:g} µm, N = {column:g} µm⁻²")
    fig.text(.5,.008,"Bars: numerical refinement change     Shading: ±1 SD simulated acquisition noise     ×: unresolved net intensity",ha="center")
    fig.tight_layout(rect=(0,.035,1,.96))
    fig.savefig(out/"shape_contrasts.png",dpi=160)
    plt.close(fig)
    write_rows(out/"shape_contrasts.csv",rows)
    quartz = next(i for i,c in enumerate(cases) if c["shape"]=="shared_fragment" and c["label"]=="quartz")
    ps = next(i for i,c in enumerate(cases) if c["shape"]=="shared_fragment" and c["label"]=="PS")
    paired = []
    for j,col in enumerate(columns):
        def at(k):
            start=(k*len(columns)+j)*n
            return features[start:start+n,0]
        diff = at(quartz)-at(ps)
        for h,ch in enumerate(channels):
            paired.append(dict(nm=525,template=cases[quartz]["template"],column_per_um2=col,channel=ch,
                               quartz_minus_PS=diff[0,h],assumed_noise_sd=np.nanstd(diff[1:,h],ddof=1)))
    write_rows(out/"shared_fragment_material_contrast.csv",paired)


def load_blanks(path,channels):
    rows = read_rows(path)
    selected = [r for r in rows if r["label"]=="blank" and float(r["nm"])==525 and r["qc"] in ("ok","weak_reference")]
    if len({r["settings"] for r in selected})>1:
        raise ValueError("Select matched 525 nm blank acquisitions from one optical configuration.")
    if len({r["day"] for r in selected})<2:
        return {}
    if len(set((r["day"],r["sample"]) for r in selected))!=len(selected):
        raise ValueError("Duplicate blank acquisition")
    result={}
    for ch in channels:
        data=[(r["day"],float(r[ch])) for r in selected if np.isfinite(float(r[ch]))]
        if len({day for day,_ in data})>=2:
            result[ch]=np.std([v for _,v in data],ddof=1)
    return result

