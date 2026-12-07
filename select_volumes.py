#!/usr/bin/env python
"""Select DWI volumes by b-value shell, optionally subsampling each shell to N uniformly spread directions.

Writes a comma-separated, 0-based, ascending list of volume indices (the MRtrix3 `mrconvert -coord 3` format) to
--out, and prints a per-shell summary. Volumes keep their acquisition order.

Shell membership: a volume belongs to shell b if |bval - b| <= --tolerance; it is a b=0 volume if
bval <= --bzero-threshold.

Direction subsampling: for a shell with M directions and a request of N < M, the subset minimises the antipodally
symmetric electrostatic energy sum_{i<j} 1/|u_i - u_j| + 1/|u_i + u_j| (the criterion of MRtrix3 `dirgen`),
starting from a greedy farthest-point subset and refined by pairwise swaps until no swap lowers the energy.
The procedure is deterministic, so the same input always yields the same subset.

Compatible with Python 2.7 (the brainlife/mrtrix3:3.0.0 container) and Python 3.
"""

from __future__ import division, print_function

import argparse
import sys

import numpy as np


def read_fsl(path):
    with open(path) as handle:
        rows = [[float(value) for value in line.split()] for line in handle if line.strip()]
    return np.array(rows)


def pair_energy(directions):
    """Matrix of antipodally symmetric Coulomb energies between unit vectors (zero diagonal)."""
    dots = np.clip(directions.dot(directions.T), -1.0, 1.0)
    minus = np.sqrt(np.maximum(2.0 - 2.0 * dots, 1e-12))
    plus = np.sqrt(np.maximum(2.0 + 2.0 * dots, 1e-12))
    energy = 1.0 / minus + 1.0 / plus
    np.fill_diagonal(energy, 0.0)
    return energy


def min_angle_deg(directions):
    """Smallest angle between any two directions, treating u and -u as the same axis."""
    dots = np.abs(np.clip(directions.dot(directions.T), -1.0, 1.0))
    np.fill_diagonal(dots, 0.0)
    return float(np.degrees(np.arccos(dots.max())))


def select_subset(directions, count):
    """Return sorted positions (into `directions`) of a `count`-direction subset with low electrostatic energy."""
    total = len(directions)
    energy = pair_energy(directions)
    axis_cos = np.abs(np.clip(directions.dot(directions.T), -1.0, 1.0))

    # Greedy farthest-point start: begin at the direction least aligned with the rest of the set, then repeatedly
    # add the direction whose nearest selected axis is farthest away.
    chosen = [int(np.argmin(axis_cos.sum(axis=1)))]
    while len(chosen) < count:
        nearest = axis_cos[:, chosen].max(axis=1)
        nearest[chosen] = np.inf
        chosen.append(int(np.argmin(nearest)))

    selected = np.zeros(total, dtype=bool)
    selected[chosen] = True

    # Swap refinement: replace a selected direction with an unselected one whenever it lowers the total energy.
    improved = True
    while improved:
        improved = False
        for out_idx in np.flatnonzero(selected):
            others = selected.copy()
            others[out_idx] = False
            current = energy[out_idx, others].sum()
            candidates = np.flatnonzero(~selected)
            costs = energy[np.ix_(candidates, np.flatnonzero(others))].sum(axis=1)
            best = int(np.argmin(costs))
            if costs[best] < current - 1e-9:
                selected[out_idx] = False
                selected[candidates[best]] = True
                improved = True
    return np.flatnonzero(selected)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--bvals", required=True)
    parser.add_argument("--bvecs", required=True)
    parser.add_argument("--shells", required=True, help="comma-separated b-values, e.g. 1000 or 1000,2000")
    parser.add_argument("--num-directions", type=int, default=0, help="directions kept per shell; 0 keeps all")
    parser.add_argument("--with-bzero", choices=["true", "false"], default="true")
    parser.add_argument("--tolerance", type=float, default=100.0)
    parser.add_argument("--bzero-threshold", type=float, default=50.0)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    bvals = read_fsl(args.bvals).ravel()
    bvecs = read_fsl(args.bvecs)
    if bvecs.shape[0] != 3:
        bvecs = bvecs.T
    if bvecs.shape != (3, len(bvals)):
        sys.exit("bvecs shape %s does not match %d bvals" % (bvecs.shape, len(bvals)))
    vectors = bvecs.T
    norms = np.linalg.norm(vectors, axis=1)

    shells = [float(value) for value in args.shells.split(",") if value.strip()]
    keep = []

    if args.with_bzero == "true":
        bzeros = np.flatnonzero(bvals <= args.bzero_threshold)
        if len(bzeros) == 0:
            sys.exit("with_bzero is true but no volume has bval <= %g" % args.bzero_threshold)
        keep.extend(bzeros.tolist())
        print("b=0: %d volumes kept" % len(bzeros))

    for shell in shells:
        members = np.flatnonzero((np.abs(bvals - shell) <= args.tolerance) & (bvals > args.bzero_threshold))
        if len(members) == 0:
            sys.exit("no volume found for shell b=%g (tolerance %g)" % (shell, args.tolerance))
        if np.any(norms[members] < 0.5):
            sys.exit("shell b=%g contains volumes with a zero-length gradient direction" % shell)
        directions = vectors[members] / norms[members][:, None]
        if 0 < args.num_directions < len(members):
            subset = members[select_subset(directions, args.num_directions)]
        elif args.num_directions > len(members):
            sys.exit("shell b=%g has %d directions; cannot keep %d" % (shell, len(members), args.num_directions))
        else:
            subset = members
        kept = vectors[subset] / norms[subset][:, None]
        print("b=%g: %d of %d directions kept; min angle between axes %.1f deg (all %d: %.1f deg)"
              % (shell, len(subset), len(members), min_angle_deg(kept), len(members), min_angle_deg(directions)))
        keep.extend(subset.tolist())

    keep = sorted(set(keep))
    with open(args.out, "w") as handle:
        handle.write(",".join(str(index) for index in keep) + "\n")
    print("total: %d of %d volumes" % (len(keep), len(bvals)))


if __name__ == "__main__":
    main()
