# Two-tape quench runs

BELFEM runs of two stacked REBCO tapes with a weak spot, ramped past the critical
current, to make training data for a quench detector and locator.

## Layout

- `container/`: `Containerfile` (Ubuntu 24.04 + SCLS from belfem.lbl.gov + gmsh) and
  `build.sh` (builds BELFEM inside the container).
- `plugin/`: current ramp and weak spot, from `examples/tapestack3d_quench/src` with the
  ramp rate, weak-spot position, radius, Jc left, tape and start time turned into
  compile-time macros.
- `configs/`: one YAML file per run with every setting.
- `scripts/`: `launch.py` (config to container run), `run_case.sh` (compile plugin,
  mesh, run), `extract_samples.py` (field maps), `make_sensors.py` (sensor table).

## Not included

The geometry (`.geo`) and deck (`input.conf`) used for the first runs are not in this
repository. New ones will be written from `examples/tapestack3d_quench`.

## Run

```
podman build -t belfem-env -f projects/twotape_quench/container/Containerfile .
python projects/twotape_quench/scripts/launch.py projects/twotape_quench/configs/twotape_D0.yaml <work_dir> --dry-run
```
