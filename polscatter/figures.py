"""Publication/export figures from the same tabulated metrics used in reports."""
import numpy as np
import matplotlib
# 使用非交互后端，命令行运行时可直接写 PNG。
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .data import CHANNELS, LABELS, read_config, read_rows


# 读取已有 CSV 和选模记录，刷新图表，无需重新训练或更换原始计时。
def plot_saved(source, out):
    run = read_config(source / "run.json")
    rows = read_rows(source / "metrics.csv")
    for row in rows:
        row["k"] = int(row["k"])
        for key in ("cv_macro_f1", "latency_median_us", "payload_float32_bytes"):
            row[key] = float(row[key])
    errors = []
    chosen = None
    if run["selected_pca"] is not None:
        chosen = next(row for row in rows if row["model"] == run["selected_pca"])
        errors = read_rows(source / "reconstruction.csv")
        for row in errors:
            row["k"] = int(row["k"])
            for key in ("nm", "rmse", "blank_sd"):
                row[key] = float(row[key])
    plot(out, rows, errors, read_rows(source / "confusion.csv"), chosen)


# 生成四类图：PCA 对比、逐波长重建误差、桌面开销与留出混淆矩阵。
def plot(out, rows, errors, matrices, chosen):
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
    # 仅在存在 PCA 重建结果时画前两张图。左边显示训练组交叉验证成绩，右边显示留出重建误差。
    if errors:
        compressed=[r for r in rows if r["k"]]
        ks=[r["k"] for r in compressed]
        fig,axes=plt.subplots(1,2,figsize=(10,4),layout="constrained")
        axes[0].plot(ks,[r["cv_macro_f1"] for r in compressed],"o-",label="Grouped training CV")
        axes[0].axvline(chosen["k"],color="0.5",ls="--",label="Selected k")
        axes[0].set(xlabel="Principal components kept",ylabel="Macro F1",ylim=(0,1.03),xticks=ks)
        axes[0].legend(fontsize=9)
        for ch in CHANNELS:
            rmse=[np.sqrt(np.mean([e["rmse"]**2 for e in errors if e["channel"]==ch and e["k"]==k])) for k in ks]
            # 对数坐标无法画零值，因此全为零的通道仅在图例标识。
            if max(rmse)>0:
                axes[1].semilogy(ks,rmse,"o-",label=ch)
            else:
                axes[1].plot([],[],color="0.5",label=ch+" = 0")
        axes[1].set(xlabel="Principal components kept",ylabel="Held-out reconstruction RMSE",xticks=ks)
        axes[1].legend()
        fig.savefig(out/"pca_tradeoff.png",dpi=180)
        plt.close(fig)
        fig,axes=plt.subplots(3,1,figsize=(8,6),sharex=True,layout="constrained")
        # 逐通道画所选 PCA 方案的波长分辨误差，只有空白标准差有效时才叠加散点。
        for ax,ch in zip(axes,CHANNELS):
            channel=[e for e in errors if e["channel"]==ch and e["k"]==chosen["k"]]
            waves=[e["nm"] for e in channel]
            ax.plot(waves,[e["rmse"] for e in channel],label=f'{ch} RMSE')
            measured=[e for e in channel if np.isfinite(e["blank_sd"])]
            if measured:
                ax.scatter([e["nm"] for e in measured],[e["blank_sd"] for e in measured],label="Across-day blank SD",marker="x")
            ax.set_ylabel(ch)
            ax.legend(loc="upper right")
        axes[-1].set_xlabel("Wavelength (nm)")
        fig.savefig(out/"reconstruction_spectrum.png",dpi=180)
        plt.close(fig)
    fig,axes=plt.subplots(1,3,figsize=(10,3.6),sharey=True,layout="constrained")
    # 每行一个模型，三列共用模型顺序，分别比较训练组 F1、推理时延和特征字节数。
    positions = np.arange(len(rows))
    axes[0].set(yticks=positions, yticklabels=[r["model"] for r in rows], ylabel="Model")
    axes[0].invert_yaxis()
    for ax, key, title, precision in zip(
        axes, ("cv_macro_f1", "latency_median_us", "payload_float32_bytes"),
        ("Grouped training CV macro F1", "Median latency (µs/sample)", "Feature payload (bytes/sample)"),
        (3, 1, 0),
    ):
        values = [r[key] for r in rows]
        ax.scatter(values, positions, zorder=3)
        for y, value in zip(positions, values):
            ax.annotate(f"{value:.{precision}f}", (value, y), xytext=(6, 0),
                        textcoords="offset points", va="center", fontsize=9)
        ax.set_xlabel(title)
        ax.grid(axis="y", alpha=.2)
        ax.margins(x=.25, y=.12)
        if key == "payload_float32_bytes":
            ax.set_xscale("log")
    fig.savefig(out/"deployment_tradeoff.png",dpi=180)
    plt.close(fig)
    selected=["A","B"]+([chosen["model"]] if chosen else [])+["D"]
    fig,axes=plt.subplots(1,len(selected),figsize=(3.1*len(selected),3.2),layout="constrained")
    for ax,tag in zip(axes,selected):
        # 按真实类别和预测类别显式配对。格中文字是计数，颜色是该真实类别内的比例。
        counts = {(v["true"], v["predicted"]): int(v["count"]) for v in matrices if v["model"] == tag}
        m = np.array([[counts[actual, predicted] for predicted in LABELS] for actual in LABELS])
        ax.imshow(m/m.sum(axis=1,keepdims=True),vmin=0,vmax=1,cmap="Blues")
        for i,j in np.ndindex(m.shape):
            ax.text(j,i,str(m[i,j]),ha="center",va="center",color="white" if m[i,j]>.55*m[i].sum() else "black")
        ax.set(title=tag,xticks=range(3),yticks=range(3),xticklabels=LABELS,yticklabels=LABELS,xlabel="Predicted")
    axes[0].set_ylabel("True")
    fig.savefig(out/"confusion.png",dpi=180)
    plt.close(fig)
