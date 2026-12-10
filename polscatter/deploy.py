"""Apply a saved model; explicit PCA can export and reconstruct the transmitted scores."""
import numpy as np
from .benchmark import scores
from .data import CHANNELS, load_dataset, select_lines, write_rows


# 读取保存的模型及数据集，输出每个样品的预测类别、各类分数和可选的 PCA 产物。
def predict(model,dataset,out):
    d=load_dataset(dataset)
    with np.load(model,allow_pickle=False) as f:
        state=dict(f)
    if str(state.get("schema","absolute-linear-v1"))!=str(d.get("schema","absolute-linear-v1")):
        raise ValueError("Model and input have different blank reference conventions.")
    # 按模型记录的波长和通道顺序取特征；实测缺测不会靠邻近波长替补。
    idx=[CHANNELS.index(str(c)) for c in state["channels"]]
    # Missing/QC channels are never imputed from the class or surrounding lasers.
    selected=d["X"][:,:,idx]
    x=select_lines(selected,d["nm"],state["nm"],str(d["domain"])=="simulation")
    # 按与训练相同的顺序展平特征，并复用训练时的 float32 输入量化。
    x=x.transpose(0,2,1).reshape(len(x),-1).astype("float32").astype(float)
    # SVM 为各类别给出决策分数，最大者对应预测类别；这些分数不是概率。
    values=scores(state,x)
    labels=state["labels"]
    write_rows(out/"predictions.csv",[dict(sample=s,predicted=labels[v.argmax()],
               **{f"score_{lab}":a for lab,a in zip(labels,v)}) for s,v in zip(d["sample"],values)])
    # 显式 PCA 模型额外保存 float32 主成分系数，并逆变换为物理通道，便于检查压缩误差。
    if "projection" in state:
        z=((x-state["mean"])/state["scale"]-state["pcenter"])@state["projection"].T
        z=z.astype("float32")
        xhat=(z.astype(float)@state["projection"]+state["pcenter"])*state["scale"]+state["mean"]
        np.save(out/"scores_float32.npy",z)
        np.savez_compressed(out/"reconstructed.npz",X=xhat.reshape(len(x),len(idx),-1).transpose(0,2,1),
                            sample=d["sample"],nm=state["nm"],channels=state["channels"])
