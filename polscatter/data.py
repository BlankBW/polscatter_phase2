import csv
import json
from pathlib import Path
import numpy as np

# 集中定义工程根目录、类别与通道顺序，供仿真、训练和预测共用。
ROOT = Path(__file__).resolve().parents[1]
LABELS = ("algae", "quartz", "PS")
CHANNELS = ("Tapp", "q", "u")


# 允许读取带 UTF-8 BOM 的配置文件，例如从 Windows 编辑器保存的 JSON。
def read_config(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


# 写出 UTF-8 JSON。禁用 NaN 等非标准 JSON 数值，便于其他程序读取。
def write_json(path, data):
    Path(path).write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")


# 将 CSV 读成字典列表，列名是键，数值转换由调用方按字段处理。
def read_rows(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


# 采用首行的键确定输出列，UTF-8 BOM 方便在 Windows 上打开结果表。
def write_rows(path, rows):
    if not rows:
        raise ValueError(f"No rows to export: {path}")
    with Path(path).open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


# 取启用的激光线，优先采用实测中心波长，缺失时使用标称值。
def laser_lines(path):
    rows = read_rows(path)
    active = [r for r in rows if r["enabled"] == "1"]
    values = [float(r["measured_nm"] or r["nominal_nm"]) for r in active]
    if not values or len(set(values)) != len(values) or not all(np.isfinite(values)) or min(values) <= 0:
        raise ValueError("Enabled laser wavelengths must be finite, unique and positive.")
    return np.sort(values)


# 仿真与实测共用的数据格式。X 的轴依次是样品、波长、Tapp/q/u 三个通道。
def save_dataset(path, cube, nm, ids, groups, days, labels, domain, schema="absolute-linear-v1"):
    arrays = dict(X=np.asarray(cube, dtype=float), nm=np.asarray(nm, dtype=float),
                  sample=np.asarray(ids, dtype=str), group=np.asarray(groups, dtype=str),
                  day=np.asarray(days, dtype=str), label=np.asarray(labels, dtype=str),
                  domain=np.asarray(domain),schema=np.asarray(schema))
    validate(arrays)
    np.savez_compressed(path, **arrays)


# 检查数组形状、严格递增的波长和唯一的样品号。允许 NaN 表示缺测，但拒绝无穷值。
def validate(d):
    if str(d.get("schema","absolute-linear-v1")) not in ("absolute-linear-v1","blank-linear-v2"):
        raise ValueError("Legacy three-channel commands require a compatible linear-Stokes dataset.")
    x, nm = d["X"], d["nm"]
    if x.ndim != 3 or nm.ndim != 1 or x.shape[1:] != (len(nm), 3) or not len(x) or not len(nm):
        raise ValueError("Expected sample × wavelength × [Tapp,q,u].")
    if not np.all(np.isfinite(nm)) or not np.all(np.diff(nm) > 0) or np.isinf(x).any():
        raise ValueError("Invalid wavelength grid or infinite feature.")
    if str(d["domain"]) not in {"simulation", "measurement"}:
        raise ValueError("Unknown domain.")
    for key in ("sample", "group", "day", "label"):
        if d[key].shape != (len(x),) or any(not str(v).strip() for v in d[key]):
            raise ValueError(f"Invalid sample metadata: {key}")
    if len(set(d["sample"])) != len(x):
        raise ValueError("Each sample ID must identify one preparation record.")


# 读取可移植的 NumPy 二进制数据，再检查它是否符合项目的数据约定。
def load_dataset(path):
    with np.load(path, allow_pickle=False) as f:
        result = {key: f[key] for key in f.files}
    validate(result)
    return result


# 逐条匹配所需的激光波长。只有调用方明确允许时才插值，最终选出的数据必须有效。
def select_lines(x, nm, lines, interpolate=False):
    values = []
    for line in lines:
        close = np.flatnonzero(np.isclose(nm, line, atol=1e-6, rtol=0))
        if len(close):
            values.append(x[:,close[0],:])
            continue
        right = np.searchsorted(nm, line)
        if not interpolate or right == 0 or right == len(nm):
            raise ValueError(f"No supported spectral data at {line:g} nm")
        alpha = (line - nm[right-1]) / (nm[right] - nm[right-1])
        values.append((1-alpha)*x[:,right-1,:] + alpha*x[:,right,:])
    result = np.stack(values, axis=1)
    if not np.isfinite(result).all():
        raise ValueError("Selected laser set has missing values; use a common measured subset or remeasure.")
    return result
