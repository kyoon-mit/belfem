"""Launch one BELFEM two-tape run from a config file.

usage: python launch.py <config.yaml> <work_dir> [--dry-run]

<work_dir> is the host folder mounted as /work in the container; it holds the BELFEM
source (src/), its build (build/), and runs/<case>/ prepared from the deck template.
The config is copied into runs/<case>/config.yaml.
"""
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

cfg_path, work = Path(sys.argv[1]), Path(sys.argv[2])
dry = "--dry-run" in sys.argv
cfg = yaml.safe_load(cfg_path.read_text())
case, d, run = cfg["case"], cfg["defect"], cfg["run"]
sign = -1 if d["tape"] == 1 else 1
args = ["/work/run_case.sh", case, str(sign), str(d["x0_m"]), str(d["z0_m"]),
        str(d["radius_m"]), str(d["jc_left"]), str(run["nprocs"]), str(d["t0_s"])]
cmd = ["podman", "run", "-d", "--rm", "--name", f"belfem-{case}",
       "--storage-opt", "overlay.ignore_chown_errors=true", "-e", "TERM=xterm",
       "-v", f"{work}:/work:z", "belfem-env", *args]
print(" ".join(cmd))
if not dry:
    shutil.copy(cfg_path, work / "runs" / case / "config.yaml")
    subprocess.run(cmd, check=True)
