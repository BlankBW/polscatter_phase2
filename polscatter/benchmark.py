"""Portable affine inference and isolated single-sample deployment benchmarks."""
import argparse
import os
from pathlib import Path
import platform
import sys
import threading
from time import perf_counter, perf_counter_ns
import numpy as np
import psutil
from threadpoolctl import threadpool_limits

from .data import write_json


def coefficients(pipe):
    norm = pipe.named_steps["scale"]
    svm = pipe.named_steps["svm"]
    state = dict(mean=norm.mean_,scale=norm.scale_,coef=svm.coef_,bias=svm.intercept_,
                 labels=svm.classes_.astype(str))
    if "pca" in pipe.named_steps:
        pca = pipe.named_steps["pca"]
        state.update(projection=pca.components_,pcenter=pca.mean_)
    return state


def fused(state):
    w, b = state["coef"], state["bias"].copy()
    if "projection" in state:
        w = w @ state["projection"]
        b -= w @ state["pcenter"]
    w = w/state["scale"]
    return dict(coef=w,bias=b-w@state["mean"],labels=state["labels"])


def scores(state, x):
    if "scale" in state:
        x = (x-state["mean"])/state["scale"]
    if "projection" in state:
        x = (x-state["pcenter"]) @ state["projection"].T
    return x @ state["coef"].T + state["bias"]


class MemoryProbe:
    """Sample RSS at 1 ms and include boundary readings; peak is a sampled lower bound."""
    def __enter__(self):
        self.proc = psutil.Process()
        self.base = self.peak = self.proc.memory_info().rss
        self.stop = threading.Event()
        def monitor():
            while not self.stop.wait(0.001):
                self.peak = max(self.peak,self.proc.memory_info().rss)
        self.thread = threading.Thread(target=monitor,daemon=True)
        self.thread.start()
        self.t0 = perf_counter()
        return self

    def __exit__(self,*_):
        self.seconds = perf_counter()-self.t0
        self.stop.set()
        self.thread.join()
        self.peak = max(self.peak,self.proc.memory_info().rss)


def run(path, vector, result):
    # Each invocation is a clean process. No training data or sklearn models loaded.
    with threadpool_limits(limits=1):
        x = np.load(vector,allow_pickle=False)
        with MemoryProbe() as probe:
            with np.load(path,allow_pickle=False) as f:
                state = dict(f)
            for _ in range(100):
                scores(state,x).argmax()
            times = np.empty(1000)
            for i in range(len(times)):
                t = perf_counter_ns()
                scores(state,x).argmax()
                times[i] = (perf_counter_ns()-t)/1000
        write_json(result,dict(latency_median_us=float(np.median(times)),latency_p95_us=float(np.percentile(times,95)),
                               rss_base_bytes=probe.base,rss_peak_bytes=probe.peak,rss_delta_bytes=probe.peak-probe.base,
                               model_file_bytes=Path(path).stat().st_size,python=sys.version.split()[0],
                               processor=platform.processor(),platform=platform.platform(),threads=1,
                               input_dtype=str(x.dtype),coefficient_dtype=str(state["coef"].dtype)))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("model")
    parser.add_argument("sample")
    parser.add_argument("result")
    a=parser.parse_args()
    run(a.model,a.sample,a.result)
