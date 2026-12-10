"""Differential Mueller matrices (I,Q,U block in µm²/sr) and extinction in µm²."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.special import roots_legendre
from scipy.stats import qmc
from scattnlay import scattnlay


def angular_nodes(edges, orders):
    nodes = []
    rules = []
    for order in orders:
        x, weights = roots_legendre(order)
        rings = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            theta = (lo + hi + (hi - lo) * x) / 2
            solid_angle = np.pi * np.deg2rad(hi-lo) * weights * np.sin(np.deg2rad(theta))
            rings.append((theta, solid_angle))
            nodes.extend(theta)
        rules.append(rings)
    return np.unique(nodes), rules


def annular_cross_sections(theta, mueller, rule):
    """Uniform SO(2) rotation about the beam of an isotropic mirror-symmetric ensemble."""
    # R(-phi) M R(phi) has azimuthal average M11 for I,
    # (M22+M33)/2 for linear Stokes retention. All shapes have a mirror plane.
    terms = np.stack([mueller[:, 0, 0], (mueller[:, 1, 1]+mueller[:, 2, 2])/2], axis=1)
    return np.array([weights @ terms[np.searchsorted(theta, angles)] for angles, weights in rule])


def sphere(diameter, wavelength, relative_indices, theta):
    k = 2*np.pi / wavelength
    x = diameter*k/2
    radii = x*np.array([0.8**(1/3), 1.] if len(relative_indices)==2 else [1.])
    _, qe, _, _, _, _, _, _, s1, s2 = scattnlay(radii, relative_indices.astype(complex), np.deg2rad(theta))
    mat = np.zeros((len(theta), 3, 3))
    mat[:, 0, 0] = mat[:, 1, 1] = (abs(s1)**2+abs(s2)**2)/(2*k*k)
    mat[:, 0, 1] = mat[:, 1, 0] = (abs(s2)**2-abs(s1)**2)/(2*k*k)
    mat[:, 2, 2] = (s2*s1.conjugate()).real/(k*k)
    return np.pi*(diameter/2)**2 * qe, mat


def voxelize(template, grid, seed, layers):
    """Mirror-symmetric proxies. ADDA rescales occupied volume to the exact equivalent radius."""
    axes = np.asarray(template["axes"], float)
    scaled = grid * axes / axes.max()
    indices = np.indices(tuple(np.ceil(scaled).astype(int))).reshape(3,-1).T
    xyz = (indices - (indices.max(axis=0)/2)) * (2/scaled)
    geom = template["geometry"]
    rng = np.random.default_rng(seed)
    radius = np.linalg.norm(xyz, axis=1)
    if geom in ("sphere", "coated_ellipsoid", "spheroid"):
        inside = radius <= 1
    elif geom in ("rounded", "faceted"):
        # Seeded supporting planes cut a convex, irregular particle; reflect in z.
        normals = rng.normal(size=(14,3))
        normals /= np.linalg.norm(normals, axis=1)[:,None]
        points = xyz.copy()
        points[:,2] = abs(points[:,2])
        normals[:,2] = abs(normals[:,2])
        bounds = rng.uniform(0.68, 0.95, len(normals))
        inside = np.max(abs(xyz), axis=1) <= 1
        if geom == "rounded":
            inside &= radius <= 1
            bounds += 0.14
        for normal, bound in zip(normals, bounds):
            inside &= (points @ normal <= bound)
    else:
        raise ValueError(f"Unknown geometry {geom}")
    coordinates = indices[inside]
    layer_ids = np.where(radius[inside]<=0.8**(1/3), 1, 2) if layers==2 else np.ones(len(coordinates), int)
    if not len(coordinates) or len(np.unique(layer_ids)) != layers:
        raise ValueError("Voxel grid does not resolve the requested material domains")
    return coordinates, layer_ids


def euler_samples(count, seed):
    if count < 1 or count & (count-1):
        raise ValueError("Sobol orientation counts must be powers of two")
    unit = qmc.Sobol(3, scramble=True, seed=seed).random_base2(count.bit_length()-1)
    return np.column_stack((360*unit[:,0], np.degrees(np.arccos(2*unit[:,1]-1)), 360*unit[:,2]))


def tmatrix(python, diameter, wavelength, m, ratio, theta, angles):
    worker = Path(__file__).with_name("tmatrix_worker.py")
    args = dict(diameter=diameter, wavelength=wavelength, m=[m.real,m.imag],
                ratio=ratio, theta=theta.tolist(), orientations=angles.tolist())
    result = subprocess.run([str(python),"-E",str(worker)],input=json.dumps(args),text=True,
                            capture_output=True,check=False)
    if result.returncode or not result.stdout.strip().startswith("{"):
        raise RuntimeError(f"T-matrix failed: {result.stderr[-1500:]} {result.stdout[-500:]}")
    data = json.loads(result.stdout)
    return np.asarray(data["ext"]),np.asarray(data["matrix"]),data["version"]


def adda(exe, cache, diameter, wavelength, materials, theta, angles, coords, domains, workers, binary_hash):
    cache.mkdir(parents=True, exist_ok=True)
    geometry = np.column_stack((coords, domains)).astype("<i4")
    key = hashlib.sha256(geometry.tobytes() + theta.tobytes() + materials.tobytes() +
                         np.asarray([diameter,wavelength]).tobytes() +
                         (binary_hash+"-v1").encode()).hexdigest()
    folder = cache/key
    folder.mkdir(exist_ok=True)
    geomfile, directions = folder/"geometry.dat", folder/"angles.dat"
    # Publish immutable cache entries only after the full file is on disk.
    def publish(source,target):
        try:
            os.link(source,target)
        except FileExistsError:
            pass
    with TemporaryDirectory(dir=folder) as staging:
        tmp=Path(staging)
        if not geomfile.exists():
            np.savetxt(tmp/"geom",geometry,fmt="%d",header=f"Nmat={len(materials)}",comments="")
            publish(tmp/"geom",geomfile)
        if not directions.exists():
            (tmp/"dirs").write_text("global_type=pairs\nN="+str(len(theta))+"\npairs=\n"+
                                    "".join(f"{w:.12g} 0\n" for w in theta),encoding="ascii")
            publish(tmp/"dirs",directions)
    k = 2*np.pi/wavelength

    def run_one(orientation):
        output = folder/(hashlib.sha256(orientation.tobytes()).hexdigest()[:24]+".npz")
        if output.is_file():
            with np.load(output, allow_pickle=False) as saved:
                return float(saved["ext"]), saved["matrix"]
        with TemporaryDirectory(dir=folder) as work:
            out = Path(work)/"result"
            cmd = [str(exe),"-shape","read",str(geomfile),"-eq_rad",str(diameter/2),
                   "-lambda",str(wavelength),"-m"]
            for material in materials:
                cmd.extend([str(material.real),str(material.imag)])
            cmd += ["-orient",*map(str,orientation),"-scat_grid_inp",str(directions),
                    "-store_scat_grid","-ntheta","1","-dir",str(out)]
            status = subprocess.run(cmd,cwd=work,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            if status.returncode:
                raise RuntimeError(f"ADDA returned {status.returncode}: {status.stdout[-1800:]}")
            rows = np.genfromtxt(out/"mueller_scatgrid",names=True,ndmin=1)
            if len(rows)!=len(theta) or not np.allclose(rows["theta"],theta,atol=.0051):
                raise ValueError("ADDA output does not match requested angle grid")
            matrix = np.stack([rows[f"s{i}{j}"] for i in (1,2,3) for j in (1,2,3)],axis=1)
            matrix = matrix.reshape(-1,3,3)/k**2
            ext = np.mean([float(f.read_text().splitlines()[0].split("=")[1]) for f in sorted(out.glob("CrossSec-*"))])
            if not np.isfinite(ext) or ext<=0 or not np.isfinite(matrix).all():
                raise ValueError("Invalid ADDA result")
            tmp = Path(work)/"one.npz"
            np.savez_compressed(tmp,ext=ext,matrix=matrix)
            publish(tmp,output)
            return ext,matrix
    with ThreadPoolExecutor(max_workers=workers) as pool:
        values = list(pool.map(run_one,angles))
    ext,mat = zip(*values)
    return np.asarray(ext),np.asarray(mat)

