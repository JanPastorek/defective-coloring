# Defective Coloring

This repository contains the paper-specific code and the `surftri` sources used to generate the triangulation inputs for the experiments on defective coloring.

## Included files

- `defectColorability.py`: CP-SAT checker for mixed-defect colorability on triangulations.
- `DefectColorability.ipynb`: notebook version of the same formulation and small exploratory checks.
- `surftri/`: the source and support files needed to compile `surftri` locally.

## Excluded files

Large generated artifacts are not checked in:

- `torus_triangulations_*.txt`
- `torus_counts_*.txt`
- `checkpoint.json`
- `infeasible.jsonl`
- solver logs and other transient outputs

Generate the triangulation lists locally with `surftri`, then place the resulting `torus_triangulations_n*.txt` files in the repository root before running the checker.

## Requirements

- Python 3.10+ with `networkx`, `matplotlib`, and `ortools`
- A C compiler such as `gcc`
- `make`

Install the Python dependencies with:

```bash
pip install -r requirements.txt
```

## Build `surftri`

Compile the generator from the `surftri/` directory:

```bash
cd surftri
make
```

The build produces a `surftri` binary in that directory.

## Generate triangulations

The paper workflow uses `surftri` to enumerate triangulations, then feeds those files into the CP-SAT checker.

Example for toroidal triangulations:

```bash
cd surftri
./surftri -v -u -pc1 14 1 > ../torus_triangulations_n14.txt
```

Repeat with the desired number of vertices and surface parameters. The checker script expects files named like `torus_triangulations_n7.txt` through `torus_triangulations_n14.txt` in the repository root.

## Run the checker

From the repository root:

```bash
python defectColorability.py
```

The script:

- loads or creates `checkpoint.json`
- writes infeasible instances to `infeasible.jsonl`
- appends runtime information to `solver.log`
- resumes from the latest processed line when rerun

By default it checks `(0,0,1,2)`-defective colorability for triangulations with 7 to 14 vertices.

## Notebook

Open `DefectColorability.ipynb` in Jupyter or VS Code. The notebook mirrors the same formulation and examples, and it expects the triangulation files to be available locally in the working directory.

## Paper note

The computational claim in the paper is based on exhaustive checks of the generated triangulations up to 14 vertices for the defect patterns discussed above.
