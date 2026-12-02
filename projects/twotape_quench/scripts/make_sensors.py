"""Shrink BELFEM two-tape runs to sensor readings over time.

usage: python make_sensors.py <runs_dir> <out_dir>
Writes, per case, <out_dir>/<case>.csv and <case>.npz (same columns, one row per 50 ms
snapshot), and <out_dir>/labels.json with the weak-spot settings from <runs_dir>/cases.txt.

Columns:
  time_s                       snapshot time
  I_stack [A], U_stack [V]     current through the whole stack and its end-to-end voltage
                               (BELFEM I_1, U_1; current enters and leaves through the solder ends)
  T1_z<k>, T2_z<k> [K]         thermometer on tape 1 / 2 at x = 0, z = k mm
  B{x,y,z}_{up,dn}_z<k> [T]    Hall probe 1 mm above (up) / below (dn) the stack at x = 0, z = k mm
  truth_T_max [K]              hottest point anywhere (not a sensor)
  truth_JJc_max_1, _2          highest J/Jc on tape 1 / 2 (not a sensor)
  belfem_I_2, belfem_U_2       BELFEM's second unlabeled circuit unknown; about 0, meaning not checked
"""
import glob
import json
import os
import sys

import netCDF4 as nc
import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import Delaunay

RUNS, OUT = sys.argv[1], sys.argv[2]
Z_MM = [1, 3, 5, 7, 9]          # sensor positions along the tape (mm)
PROBE_Y = {"up": 1e-3, "dn": -1e-3}


def names(d, v):
    return [b"".join(x).decode().strip() for x in d.variables[v][:]]


def read_cases(path):
    cases = {}
    for line in open(path):
        line = line.split("#")[0].strip()
        if not line:
            continue
        c, s, x0, z0, r, dep = line.split()
        cases[c] = dict(tape=1 if int(s) < 0 else 2, x0_m=float(x0), z0_m=float(z0),
                        radius_m=float(r), jc_left=float(dep))
    return cases


def run_case(case):
    files = sorted(glob.glob(os.path.join(RUNS, case, "tapestack3d.e-s.*")))
    if not files:
        return None
    d = nc.Dataset(files[0]); d.set_auto_mask(False)
    x, y, z = (d.variables["coord" + c][:] for c in "xyz")
    nv = names(d, "name_nod_var"); gv = names(d, "name_glo_var")
    blk = names(d, "eb_names").index("tape_24_ybco") + 1
    sc = np.unique(d.variables["connect%d" % blk][:] - 1)
    d.close()
    tape_nodes = [sc[y[sc] < 0], sc[y[sc] > 0]]          # tape 1 (bottom), tape 2 (top)
    tri = [Delaunay(np.c_[x[n], z[n]]) for n in tape_nodes]
    therm_pts = np.array([(0.0, k * 1e-3) for k in Z_MM])
    probe_pts = np.array([(0.0, py, k * 1e-3) for py in PROBE_Y.values() for k in Z_MM])
    air = Delaunay(np.c_[x, y, z])

    cols = ["time_s", "I_stack", "U_stack"]
    cols += ["T%d_z%d" % (t, k) for t in (1, 2) for k in Z_MM]
    cols += ["B%s_%s_z%d" % (c, s, k) for c in "xyz" for s in PROBE_Y for k in Z_MM]
    cols += ["truth_T_max", "truth_JJc_max_1", "truth_JJc_max_2", "belfem_I_2", "belfem_U_2"]

    rows = []
    for f in files:
        d = nc.Dataset(f); d.set_auto_mask(False)
        t = float(d.variables["time_whole"][0])
        g = dict(zip(gv, d.variables["vals_glo_var"][0]))
        nod = {k: d.variables["vals_nod_var%d" % (i + 1)][0] for i, k in enumerate(nv)}
        d.close()
        T = [LinearNDInterpolator(tri[i], nod["T"][n])(therm_pts) for i, n in enumerate(tape_nodes)]
        B = [LinearNDInterpolator(air, nod[c])(probe_pts) for c in ("Bx", "By", "Bz")]
        jjc = np.sqrt(nod["JJCx"] ** 2 + nod["JJCy"] ** 2 + nod["JJCz"] ** 2)
        rows.append([t, g["I_1"], g["U_1"], *T[0], *T[1],
                     *np.concatenate(B), g["T_max"], jjc[tape_nodes[0]].max(), jjc[tape_nodes[1]].max(),
                     g["I_2"], g["U_2"]])
    a = np.array(rows)
    np.savetxt(os.path.join(OUT, case + ".csv"), a, delimiter=",", header=",".join(cols), comments="", fmt="%.9g")
    np.savez_compressed(os.path.join(OUT, case + ".npz"), columns=np.array(cols), data=a)
    return len(rows), t


def main():
    os.makedirs(OUT, exist_ok=True)
    cases = read_cases(os.path.join(RUNS, "cases.txt"))
    labels = {}
    for case, lab in cases.items():
        r = run_case(case)
        if r is None:
            continue
        labels[case] = dict(weak_spot=lab, snapshots=r[0], t_last_s=r[1])
        print(case, r[0], "rows, last t", r[1])
    json.dump(labels, open(os.path.join(OUT, "labels.json"), "w"), indent=1)


main()
