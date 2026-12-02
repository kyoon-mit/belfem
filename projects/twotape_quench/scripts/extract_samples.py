"""Turn BELFEM two-tape snapshots into training samples.

usage: python extract_samples.py <runs_dir> <out_dir>
Writes <out_dir>/twotape_<X>.npz per case and <out_dir>/labels.json.
"""
import glob
import json
import os
import sys

import netCDF4 as nc
import numpy as np
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator
from scipy.spatial import Delaunay

RUNS, OUT = sys.argv[1], sys.argv[2]
GX = np.linspace(-1.9e-3, 1.9e-3, 9)      # across tape width (m)
GZ = np.linspace(0.0, 10e-3, 41)           # along tape length (m)
PROBE_Z = np.linspace(1e-3, 9e-3, 5)       # Hall probes along length (m)
PROBE_Y = [1e-3, -1e-3]                    # above, below stack (m)
QUENCH_T = 1.0                             # K above bath for quench-onset label


def names(d, v):
    return [b"".join(x).decode().strip() for x in d.variables[v][:]]


def read_cases(path):
    cases = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        c, s, x0, z0, r, dep = line.split()
        cases[c] = dict(tape=1 if int(s) < 0 else 2, x0_m=float(x0), z0_m=float(z0),
                        radius_m=float(r), jc_left=float(dep))
    return cases


def main():
    os.makedirs(OUT, exist_ok=True)
    cases = read_cases(os.path.join(RUNS, "cases.txt"))
    labels = {}
    for case, lab in cases.items():
        files = sorted(glob.glob(os.path.join(RUNS, case, "tapestack3d.e-s.*")))
        if not files:
            continue
        d = nc.Dataset(files[0]); d.set_auto_mask(False)
        x, y, z = (d.variables["coord" + c][:] for c in "xyz")
        nv = names(d, "name_nod_var"); gv = names(d, "name_glo_var")
        blk = names(d, "eb_names").index("tape_24_ybco") + 1
        sc = np.unique(d.variables["connect%d" % blk][:] - 1)
        d.close()
        tape_nodes = [sc[y[sc] < 0], sc[y[sc] > 0]]      # tape 1 (bottom), tape 2 (top)
        GXX, GZZ = np.meshgrid(GX, GZ, indexing="ij")
        tri = [Delaunay(np.c_[x[n], z[n]]) for n in tape_nodes]
        pts = np.array([(0.0, py, pz) for py in PROBE_Y for pz in PROBE_Z])
        air = Delaunay(np.c_[x, y, z])

        def tape_map(vals, k):
            n = tape_nodes[k]
            f = LinearNDInterpolator(tri[k], vals[n])(GXX, GZZ)
            bad = np.isnan(f)
            if bad.any():
                f[bad] = NearestNDInterpolator(np.c_[x[n], z[n]], vals[n])(GXX[bad], GZZ[bad])
            return f

        t, glob_v, T, JJC, B = [], [], [], [], []
        for f in files:
            d = nc.Dataset(f); d.set_auto_mask(False)
            t.append(float(d.variables["time_whole"][0]))
            glob_v.append(d.variables["vals_glo_var"][0])
            nod = {k: d.variables["vals_nod_var%d" % (i + 1)][0] for i, k in enumerate(nv)}
            d.close()
            jjc = np.sqrt(nod["JJCx"] ** 2 + nod["JJCy"] ** 2 + nod["JJCz"] ** 2)
            T.append([tape_map(nod["T"], k) for k in (0, 1)])
            JJC.append([tape_map(jjc, k) for k in (0, 1)])
            B.append(np.stack([LinearNDInterpolator(air, nod[c])(pts) for c in ("Bx", "By", "Bz")], -1))
        g = np.array(glob_v)
        T = np.array(T)
        out = dict(time_s=np.array(t), T_K=T, JJc=np.array(JJC), B_T=np.array(B),
                   grid_x_m=GX, grid_z_m=GZ, probe_xyz_m=pts,
                   **{k: g[:, i] for i, k in enumerate(gv)})
        np.savez_compressed(os.path.join(OUT, case + ".npz"), **out)
        hot = np.nonzero(T.max(axis=(1, 2, 3)) > 77.5 + QUENCH_T)[0]
        if len(hot):
            i = hot[0]; k, ix, iz = np.unravel_index(T[i].argmax(), T[i].shape)
            onset = dict(time_s=t[i], tape=int(k) + 1, x_m=float(GX[ix]), z_m=float(GZ[iz]))
        else:
            onset = None
        labels[case] = dict(weak_spot=lab, snapshots=len(t), t_last_s=t[-1],
                            T_max_K=float(g[:, gv.index("T_max")].max()),
                            hotspot_onset=onset)
        print(case, len(t), "snapshots, t_last", t[-1], "T_max", labels[case]["T_max_K"], "onset", onset)
    json.dump(labels, open(os.path.join(OUT, "labels.json"), "w"), indent=1)


main()
