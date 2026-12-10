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


# 从已训练模型提取标准化、可选 PCA 和 SVM 系数，保存时无需序列化 sklearn 对象。
def coefficients(pipe):
    norm = pipe.named_steps["scale"]
    svm = pipe.named_steps["svm"]
    state = dict(mean=norm.mean_,scale=norm.scale_,coef=svm.coef_,bias=svm.intercept_,
                 labels=svm.classes_.astype(str))
    if "pca" in pipe.named_steps:
        pca = pipe.named_steps["pca"]
        state.update(projection=pca.components_,pcenter=pca.mean_)
    return state


# 把标准化、中心化、PCA 与 SVM 合成一次矩阵乘法加偏置，输入仍是完整特征。
def fused(state):
    w, b = state["coef"], state["bias"].copy()
    if "projection" in state:
        w = w @ state["projection"]
        b -= w @ state["pcenter"]
    w = w/state["scale"]
    return dict(coef=w,bias=b-w@state["mean"],labels=state["labels"])


# 显式模型依次变换再打分，合并后的模型直接打分。输出最后一轴按类别排列。
def scores(state, x):
    if "scale" in state:
        x = (x-state["mean"])/state["scale"]
    if "projection" in state:
        x = (x-state["pcenter"]) @ state["projection"].T
    return x @ state["coef"].T + state["bias"]


# 用后台线程定期采样进程的常驻内存 RSS，峰值是观测值，可能漏掉极短的峰值。
class MemoryProbe:
    """Sample RSS at 1 ms and include boundary readings; peak is a sampled lower bound."""
    # 进入计时区前记录基准 RSS 并启动采样。
    def __enter__(self):
        self.proc = psutil.Process()
        self.base = self.peak = self.proc.memory_info().rss
        self.stop = threading.Event()
        # 大约每毫秒更新一次已观测到的最高内存。
        def monitor():
            while not self.stop.wait(0.001):
                self.peak = max(self.peak,self.proc.memory_info().rss)
        self.thread = threading.Thread(target=monitor,daemon=True)
        self.thread.start()
        self.t0 = perf_counter()
        return self

    # 离开计时区时记录耗时、停止线程，并补读最终 RSS。
    def __exit__(self,*_):
        self.seconds = perf_counter()-self.t0
        self.stop.set()
        self.thread.join()
        self.peak = max(self.peak,self.proc.memory_info().rss)


# 在独立进程内测单条样品的推理耗时、模型文件大小和 RSS。
def run(path, vector, result):
    # Each invocation is a clean process. No training data or sklearn models loaded.
    with threadpool_limits(limits=1):
        x = np.load(vector,allow_pickle=False)
        with MemoryProbe() as probe:
            with np.load(path,allow_pickle=False) as f:
                state = dict(f)
            # 先预热，再记录一千次从特征到类别的时延；采集和模型读取不计入单次时延。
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
