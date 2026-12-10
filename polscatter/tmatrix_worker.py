"""JSON bridge to the NASA Mishchenko kernel in a separate PyTMatrix environment."""
import json
import os
from pathlib import Path
import sys
from importlib.metadata import version

if __name__ == "__main__":
    handles = []
    if os.name == "nt":
        for suffix in ("Library/bin", "Library/mingw-w64/bin"):
            folder = Path(sys.prefix)/suffix
            if folder.exists():
                handles.append(os.add_dll_directory(str(folder)))
                os.environ["PATH"] = str(folder)+os.pathsep+os.environ["PATH"]
    import numpy as np
    from pytmatrix.tmatrix import Scatterer
    cfg = json.load(sys.stdin)
    obj = Scatterer(radius=cfg["diameter"]/2, wavelength=cfg["wavelength"],
                    m=complex(*cfg["m"]), axis_ratio=cfg["ratio"], thet0=0., phi0=0., phi=0.)
    ext, matrix = [], []
    for alpha, beta, _ in cfg["orientations"]:
        obj.alpha, obj.beta, obj.thet = alpha, beta, 0.
        amplitude = obj.get_S()
        ext.append(float(obj.wavelength*amplitude.trace().imag))
        sampled = []
        for theta in cfg["theta"]:
            obj.thet = theta
            sampled.append(obj.get_Z()[:3,:3].tolist())
        matrix.append(sampled)
    print(json.dumps(dict(ext=ext,matrix=matrix,version=version("pytmatrix")),allow_nan=False))

