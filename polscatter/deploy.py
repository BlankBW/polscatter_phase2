"""Apply a saved model; explicit PCA can export and reconstruct the transmitted scores."""
import numpy as np
from .benchmark import scores
from .data import CHANNELS, load_dataset, select_lines, write_rows


def predict(model,dataset,out):
    d=load_dataset(dataset)
    with np.load(model,allow_pickle=False) as f:
        state=dict(f)
    idx=[CHANNELS.index(str(c)) for c in state["channels"]]
    # Missing/QC channels are never imputed from the class or surrounding lasers.
    selected=d["X"][:,:,idx]
    x=select_lines(selected,d["nm"],state["nm"],str(d["domain"])=="simulation")
    x=x.transpose(0,2,1).reshape(len(x),-1).astype("float32").astype(float)
    values=scores(state,x)
    labels=state["labels"]
    write_rows(out/"predictions.csv",[dict(sample=s,predicted=labels[v.argmax()],
               **{f"score_{lab}":a for lab,a in zip(labels,v)}) for s,v in zip(d["sample"],values)])
    if "projection" in state:
        z=((x-state["mean"])/state["scale"]-state["pcenter"])@state["projection"].T
        z=z.astype("float32")
        xhat=(z.astype(float)@state["projection"]+state["pcenter"])*state["scale"]+state["mean"]
        np.save(out/"scores_float32.npy",z)
        np.savez_compressed(out/"reconstructed.npz",X=xhat.reshape(len(x),len(idx),-1).transpose(0,2,1),
                            sample=d["sample"],nm=state["nm"],channels=state["channels"])
