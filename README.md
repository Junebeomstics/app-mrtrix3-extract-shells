# Extract shells from DWI image (multi-shell, direction subsampling)

Extracts one or more b-value shells from a DWI, optionally keeping the b=0 volumes, and can subsample each shell to a
fixed number of uniformly spread gradient directions. It extends
[Extract shell from DWI image](https://doi.org/10.25663/brainlife.app.475) (`brainlife/app-mrtrix3-split-b0s`,
branch `extract-shell-v1.0`), which keeps a single shell and every direction in it.

## Use case

Simulating a lower-quality acquisition from a richer one. For example, HCP data (b = 1000/2000/3000 s/mm²,
90 directions per shell) can be reduced to b = 1000/2000 with 30 directions per shell to match the Cam-CAN protocol,
or to b = 1000 with 30 directions to match PING.

## Config

| Key | Type | Default | Meaning |
|---|---|---|---|
| `shells` | string | `1000` | Comma-separated b-values to keep, e.g. `1000` or `1000,2000`. A volume belongs to shell b if its b-value is within 100 s/mm² of b. |
| `with_bzero` | boolean | `true` | Keep all b=0 volumes (b ≤ 50 s/mm²). |
| `num_directions` | number | `0` | Directions kept per shell. `0` keeps all. |

Input: `neuro/dwi` (`dwi`, `bvals`, `bvecs`). Output: `neuro/dwi` with the input's datatype tags.

## Method

1. `select_volumes.py` assigns volumes to shells, then, if `num_directions` is set, picks a subset of each shell's
   directions that minimises the antipodally symmetric electrostatic energy
   Σ 1/|uᵢ − uⱼ| + 1/|uᵢ + uⱼ| (the criterion used by MRtrix3 `dirgen`). It starts from a greedy
   farthest-point subset and swaps directions until no swap lowers the energy. The selection is deterministic.
   Volumes keep their acquisition order.
2. MRtrix3 `mrconvert -coord 3 <indices>` writes the selected volumes and their gradient table.

With `num_directions = 0` and a single shell, the output is identical to the original App (checked on HCP 100206,
b = 1000 with b=0: same voxels, affine, bvals and bvecs).

On HCP 100206, keeping 30 of the 90 b = 1000 directions gives an energy of 768.7 (unconstrained 30-direction optimum
from `dirgen`: 764.4) and a condition number of 3.6 for an lmax = 6 spherical harmonic fit (MRtrix3 `dirsplit` thirds:
12.5–21.1; random 30-direction subsets: median 41).

## Running locally

```bash
cp config.json.sample config.json   # edit paths and options
./main                              # needs singularity; uses docker://brainlife/mrtrix3:3.0.0
```

The log prints the kept volumes per shell and the minimum angle between kept directions.

## Citation

Please cite brainlife.io (Hayashi et al., 2024, Nature Methods, doi:10.1038/s41592-024-02237-2) and MRtrix3
(Tournier et al., 2019, NeuroImage, doi:10.1016/j.neuroimage.2019.116137).
