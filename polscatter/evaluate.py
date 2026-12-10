"""Grouped feature ablation, PCA reconstruction, and simulation-to-measurement transfer."""
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
import numpy as np
from sklearn.decomposition import PCA
from sklearn.metrics import confusion_matrix, f1_score, recall_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC
from threadpoolctl import threadpool_limits
from .benchmark import MemoryProbe, coefficients, fused, scores
from .data import CHANNELS, LABELS, ROOT, load_dataset, read_rows, select_lines, write_json, write_rows

# 候选 SVM 正则化参数、PCA 保留维数和可复现的随机种子。
C_VALUES = (0.01,0.1,1.0,10.0)
K_VALUES = (2,5,10,20)
SEED = 525


# 把 样品×波长×通道 转成 样品×特征。每行依次排入所有波长的 Tapp、q、u。
def flatten(cube):
    # Float32 recorded feature payload, float64 calculations (including affine fusion).
    # 先以 float32 表示记录特征，再转回 float64 求解，兼顾载荷口径和计算精度。
    return cube.transpose(0,2,1).reshape(len(cube),-1).astype("float32").astype("float64")


# 构建内层验证组。实测样品只要共享制备批次或日期，就通过连通关系归到同一组。
def group_keys(d):
    if str(d["domain"])=="simulation":
        return d["group"]
    # Connected components prevent reuse of a parent preparation OR a date in inner CV.
    parent = {}
    # 沿父指针找到组代表，同时缩短查找路径。
    def root(k):
        while parent.setdefault(k,k)!=k:
            parent[k]=parent[parent[k]]
            k=parent[k]
        return k
    for g,day in zip(d["group"],d["day"]):
        parent[root("g:"+g)]=root("d:"+day)
    return np.array([root("d:"+day) for day in d["day"]])


# 仅筛选样品轴上的数组，共用波长网格等元数据原样保留。
def subset(d, mask):
    return {k:(v[mask] if k in ("X","sample","group","day","label") else v) for k,v in d.items()}


# 只取三分类目标样品，并确认每类都有数据。无机对照和空白不参与三分类。
def prepare(path):
    d = load_dataset(path)
    d = subset(d,np.isin(d["label"],LABELS))
    if set(d["label"])!=set(LABELS):
        raise ValueError(f"Need samples in each of {LABELS}. SiO2 controls use label control.")
    return d


# 分层兼顾类别比例，分组保证同组样品不拆开。必要时减小折数让每折都含三类。
def folds(y, groups, maxfold):
    maxfold=min(maxfold,min(len(set(groups[y==lab])) for lab in LABELS))
    for n in range(maxfold,1,-1):
        cv=list(StratifiedGroupKFold(n,shuffle=True,random_state=SEED).split(y,y,groups))
        if all(set(y[a])==set(LABELS) and set(y[b])==set(LABELS) for a,b in cv):
            return cv
    raise ValueError("Need more independent groups/dates containing all classes for grouped validation.")


# 仿真整组留出，实测按事先指定的日期留出，同时剔除与测试组共享制备批次的训练样品。
def partition(d, test_days):
    y=d["label"]
    if str(d["domain"])=="simulation":
        if test_days:
            raise ValueError("--test-day applies to measurements.")
        return folds(y,d["group"],5)[0]
    if not test_days or not set(test_days)<=set(d["day"]):
        raise ValueError("Supply existing, predeclared measurement --test-day values.")
    test=np.isin(d["day"],test_days)
    train=~test & ~np.isin(d["group"],d["group"][test])
    if set(y[train])!=set(LABELS) or set(y[test])!=set(LABELS):
        raise ValueError("Training and held-out days must each include all three classes.")
    return np.flatnonzero(train),np.flatnonzero(test)


# 宏 F1 对三类的 F1 取等权平均。
def metric(y,pred):
    return float(f1_score(y,pred,labels=LABELS,average="macro",zero_division=0))


# 拟合顺序为标准化、可选 PCA、线性 SVM。整条流水线在每个训练折内分别拟合。
def pipeline(k,c):
    steps=[("scale",StandardScaler())]
    if k:
        steps.append(("pca",PCA(n_components=k,svd_solver="full")))
    steps.append(("svm",LinearSVC(C=c,dual=False,max_iter=20000,random_state=SEED)))
    return Pipeline(steps)


# 只用训练组交叉验证选 C。PCA 若接近秩亏就跳过该维数，同分时偏向较小的 C。
def tune(x,y,cv,k):
    results=[]
    for c in C_VALUES:
        values=[]
        for tr,va in cv:
            model=pipeline(k,c).fit(x[tr],y[tr])
            if k:
                v=model.named_steps["pca"].singular_values_
                if v[-1]<=v[0]*max(x[tr].shape)*np.finfo(float).eps:
                    return None
            values.append(metric(y[va],model.predict(x[va])))
        results.append((np.mean(values),c))
    return max(results,key=lambda v:(v[0],-v[1]))


# 从同一份留出预测生成宏 F1、各类召回率、混淆计数和逐样品结果。
def evaluate_predictions(tag,y,pred,ids):
    recalls=recall_score(y,pred,labels=LABELS,average=None,zero_division=0)
    summary=dict(model=tag,macro_f1=metric(y,pred),n_test=len(y),
                 **{f"recall_{l}":float(v) for l,v in zip(LABELS,recalls)})
    cm=confusion_matrix(y,pred,labels=LABELS)
    counts=[dict(model=tag,true=l,predicted=m,count=int(cm[i,j])) for i,l in enumerate(LABELS) for j,m in enumerate(LABELS)]
    guesses=[dict(model=tag,sample=s,true=l,predicted=p) for s,l,p in zip(ids,y,pred)]
    return summary,counts,guesses


# 保存可部署的模型参数，并在独立进程里测单样品推理代价。
def bench(tag,state,vector,out):
    path=out/(tag+".npz")
    np.savez(path,**state)
    with TemporaryDirectory(dir=out) as tmp:
        tmp=Path(tmp)
        np.save(tmp/"sample.npy",vector)
        subprocess.run([sys.executable,"-m","polscatter.benchmark",str(path),str(tmp/"sample.npy"),
                        str(tmp/"bench.json")],cwd=ROOT,check=True)
        return json.loads((tmp/"bench.json").read_text())


# 取候选激光线对应的特征。仿真可插值，实测需匹配实际波长并剔除缺测样品。
def supported_lasers(d,lines,allow_interp):
    if allow_interp:
        return select_lines(d["X"],d["nm"],lines,True),d,[]
    # QC may legitimately exclude some enrolled physical samples. Compare all arms on exactly the eligible set.
    missing=[v for v in lines if not np.any(np.isclose(v,d["nm"],rtol=0,atol=1e-6))]
    if missing:
        raise ValueError(f"No measurements at configured laser lines {missing}; use an available subset.")
    idx=[np.argmin(abs(d["nm"]-v)) for v in lines]
    valid=np.isfinite(d["X"][:,idx,:]).all(axis=(1,2))
    excluded=d["sample"][~valid].tolist()
    d=subset(d,valid)
    if set(d["label"])!=set(LABELS):
        raise ValueError("QC leaves insufficient class coverage on the active lasers.")
    return d["X"][:,idx,:],d,excluded


# 建立 A/B/C/D 对比，分别训练、评估并导出模型、指标和诊断图。
def classify(path,lines,test_days,blank_path,out):
    d=prepare(path)
    sim=str(d["domain"])=="simulation"
    laser,d,excluded=supported_lasers(d,lines,sim)
    tr,te=partition(d,test_days)
    train=subset(d,tr)
    cv=folds(train["label"],group_keys(train),4)
    # In simulation missing bands are structural, determined by source support.
    # Use only training coverage to construct the feature schema.
    # 连续谱的共同有效波段依据训练集确定；留出集用于核对覆盖并评估。
    if sim:
        valid=np.isfinite(d["X"][tr]).all(axis=(0,2))
        if not valid.any() or not np.isfinite(d["X"][te][:,valid]).all():
            raise ValueError("Incomplete test spectra on the training bands; specify a complete acquisition panel.")
        nm=d["nm"][valid]
        cube=d["X"][:,valid,:]
    else:
        # A/B/C on a sparse input are explicitly tagged measured-line analyses.
        nm,cube=lines,laser
    full=flatten(cube)
    source_y=d["label"][tr]
    # A 仅用 Tapp，B 用完整三通道，D 只取激光线，C 系列对 B 做 PCA。
    arms=[("A",flatten(cube[:,:,:1]),0),("B",full,0),("D",flatten(laser),0)]
    candidates=[k for k in K_VALUES if k<=min(full.shape[1],min(len(a)-1 for a,b in cv))]
    arms.extend([(f"C{k}",full,k) for k in candidates])
    rows,matrices,predictions,errors=[],[],[],[]
    noise={}
    if blank_path:
        for r in read_rows(blank_path):
            if not {"independent_blanks","days","schema"}.issubset(r):
                raise ValueError("Supply feature variation from independently measured sample-position blanks.")
            if r.get("schema","absolute-linear-v1")!=str(d.get("schema","absolute-linear-v1")):
                raise ValueError("Blank uncertainties and classification features use different reference conventions.")
            wave=float(r["nm"])
            if wave in noise:
                raise ValueError("Select a single matched blank configuration per wavelength.")
            noise[wave]=([float(r[c+"_sd"]) for c in CHANNELS]
                         if int(r["independent_blanks"])>=2 and int(r["days"])>=2 else [np.nan]*len(CHANNELS))
    with threadpool_limits(limits=1):
        for tag,x,k in arms:
            before=perf_counter()
            # 先在训练组内选参数，再用完整训练集重拟合；下面的预测才接触留出数据。
            best=tune(x[tr],source_y,cv,k)
            search_seconds=perf_counter()-before
            if best is None:
                continue
            cvf,c=best
            with MemoryProbe() as fit:
                pipe=pipeline(k,c).fit(x[tr],source_y)
            state=coefficients(pipe)
            pred=pipe.predict(x[te])
            summary,cm,g=evaluate_predictions(tag,d["label"][te],pred,d["sample"][te])
            matrices.extend(cm)
            predictions.extend(g)
            state.update(nm=lines if tag=="D" else nm,channels=np.array(CHANNELS[:1] if tag=="A" else CHANNELS))
            state["schema"]=d.get("schema","absolute-linear-v1")
            b=bench(tag,state,x[te[0]],out)
            summary.update(input_dimensions=x.shape[1],k=k,C=c,cv_macro_f1=cvf,cv_search_s=search_seconds,
                           fit_s=fit.seconds,fit_rss_base_bytes=fit.base,fit_rss_peak_bytes=fit.peak,
                           payload_float32_bytes=4*(k or x.shape[1]),
                           dense_macs=(x.shape[1]*k + k*len(LABELS)) if k else x.shape[1]*len(LABELS),**b)
            rows.append(summary)
            if k:
                # 排除最后的 SVM，只做标准化与 PCA。用 float32 系数逆变换，检查每个波长和通道的重建误差。
                z=pipe[:-1].transform(x[te]).astype("float32")
                restored=pipe[:-1].inverse_transform(z.astype(float))
                err=(restored-x[te]).reshape(len(te),3,len(nm))
                physical=np.sqrt(np.mean(err**2,axis=0))
                for j,wave in enumerate(nm):
                    for h,ch in enumerate(CHANNELS):
                        blank=noise.get(wave,[np.nan]*3)[h]
                        errors.append(dict(k=k,nm=wave,channel=ch,rmse=physical[h,j],blank_sd=blank,
                                           rmse_over_blank_sd=physical[h,j]/blank if blank>0 else np.nan))
                compressed_pred=state["labels"][np.argmax(z.astype(float)@state["coef"].T+state["bias"],axis=1)]
                summary["score_float32_agreement"]=float(np.mean(compressed_pred==pred))
                # 将各线性步骤合并为一次仿射打分，逐样品核对分数和类别。
                merged=fused(state)
                reference=pipe.decision_function(x[te])
                computed=scores(merged,x[te])
                delta=float(np.max(np.abs(reference-computed)))
                if not np.allclose(reference,computed,atol=1e-6,rtol=1e-6) or not np.array_equal(merged["labels"][computed.argmax(axis=1)],pred):
                    raise ValueError(f"Affine fusion failed: maximum score discrepancy {delta:g}.")
                merged.update(nm=nm,channels=np.array(CHANNELS))
                merged["schema"]=state["schema"]
                fb=bench(tag+"_fused",merged,x[te[0]],out)
                summary["fused_max_score_error"]=delta
                summary["fused_dense_macs"]=x.shape[1]*len(LABELS)
                for field in ("latency_median_us","latency_p95_us","model_file_bytes","rss_peak_bytes"):
                    summary["fused_"+field]=fb[field]
    # Uniform CSV schema across baselines and compressed models.
    keys=list(dict.fromkeys(key for row in rows for key in row))
    write_rows(out/"metrics.csv",[{key:r.get(key,"") for key in keys} for r in rows])
    write_rows(out/"confusion.csv",matrices)
    write_rows(out/"predictions.csv",predictions)
    if errors:
        write_rows(out/"reconstruction.csv",errors)
    # 仅用训练组交叉验证成绩选择报告中的 PCA 方案，同分取维数更小者。
    pca_rows=[r for r in rows if r["k"]]
    chosen=max(pca_rows,key=lambda r:(r["cv_macro_f1"],-r["k"])) if pca_rows else None
    write_json(out/"run.json",dict(domain=str(d["domain"]),source=str(Path(path).resolve()),seed=SEED,
               wavelength_count=len(nm),laser_nm=lines.tolist(),classes=list(LABELS),excluded_qc=excluded,
               selected_pca=chosen["model"] if chosen else None,selection="training-group CV macro F1; ties choose smaller k",
               train_groups=len(set(d["group"][tr])),test_groups=len(set(d["group"][te])),
               inner_folds=[dict(train=train["sample"][a].tolist(),validation=train["sample"][b].tolist()) for a,b in cv]))
    train_ids=set(tr)
    test_ids=set(te)
    write_rows(out/"split.csv",[dict(sample=s,group=g,day=day,label=l,
               partition="train" if i in train_ids else ("test" if i in test_ids else "purged"))
               for i,(s,g,day,l) in enumerate(zip(d["sample"],d["group"],d["day"],d["label"]))])
    from .figures import plot
    plot(out,rows,errors,matrices,chosen)


# 联合训练时，每个数据域内三类总权重相同，ratio 控制仿真权重相对于实测权重的比例。
def joint_fit(xs,ys,xr,yr,ratio,c):
    # Equal total weight per class within each domain. Ratio is total simulation
    # weight relative to the measured training set; it is selected in real-data CV.
    # 将每类分到的总权重平均给该类样品。
    def weights(y,total):
        return np.array([total/(len(LABELS)*np.sum(y==lab)) for lab in y])
    w=np.r_[weights(ys,ratio*len(yr)),weights(yr,len(yr))]
    x=np.concatenate((xs,xr))
    y=np.concatenate((ys,yr))
    return pipeline(0,c).fit(x,y,scale__sample_weight=w,svm__sample_weight=w)


# 对比纯仿真、纯实测和联合训练，三个模型统一在预留的实测日期上评估。
def transfer(sim_path,measured_path,lines,test_days,out):
    sim,real=prepare(sim_path),prepare(measured_path)
    if str(sim.get("schema","absolute-linear-v1"))!=str(real.get("schema","absolute-linear-v1")):
        raise ValueError("Simulation and measurement have different blank reference conventions. Regenerate compatible inputs.")
    if str(sim["domain"])!="simulation" or str(real["domain"])!="measurement":
        raise ValueError("Expected simulation followed by measurement.")
    sc,sim,_=supported_lasers(sim,lines,True)
    rc,real,excluded=supported_lasers(real,lines,False)
    xs,xr=flatten(sc),flatten(rc)
    ys,yr=sim["label"],real["label"]
    tr,te=partition(real,test_days)
    cv=folds(yr[tr],group_keys(subset(real,tr)),4)
    with threadpool_limits(limits=1):
        _,cs=tune(xs,ys,folds(ys,sim["group"],4),0)
        _,cr=tune(xr[tr],yr[tr],cv,0)
        # 联合训练的仿真权重和正则化参数都在实测训练组内选择。
        trials=[]
        for ratio in (0.1,0.5,1.0):
            for c in C_VALUES:
                values=[]
                for a,b in cv:
                    model=joint_fit(xs,ys,xr[tr[a]],yr[tr[a]],ratio,c)
                    values.append(metric(yr[tr[b]],model.predict(xr[tr[b]])))
                trials.append((float(np.mean(values)),ratio,c))
        _,ratio,c=max(trials,key=lambda t:(t[0],-t[1],-t[2]))
        models={"simulation_only":pipeline(0,cs).fit(xs,ys),"measurement_only":pipeline(0,cr).fit(xr[tr],yr[tr]),
                "joint":joint_fit(xs,ys,xr[tr],yr[tr],ratio,c)}
    rows,matrices,guesses=[],[],[]
    for tag,model in models.items():
        score,cm,p=evaluate_predictions(tag,yr[te],model.predict(xr[te]),real["sample"][te])
        rows.append(score)
        matrices.extend(cm)
        guesses.extend(p)
        np.savez(out/(tag+".npz"),**coefficients(model),nm=lines,channels=np.array(CHANNELS),schema=real.get("schema","absolute-linear-v1"))
    write_rows(out/"metrics.csv",rows)
    write_rows(out/"predictions.csv",guesses)
    write_rows(out/"confusion.csv",matrices)
    write_json(out/"transfer.json",dict(lasers=lines.tolist(),test_days=test_days,train=real["sample"][tr].tolist(),
               blind_test=real["sample"][te].tolist(),excluded_qc=excluded,joint_source_weight_ratio=ratio,
               C={"simulation_only":cs,"measurement_only":cr,"joint":c}))
