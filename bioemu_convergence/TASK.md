# Task: Write and test a convergence analysis script for BioEmu structural ensembles

## Background

BioEmu (github.com/microsoft/bioemu) generates independent equilibrium samples of protein structures. Unlike MD trajectories, there's no autocorrelation — frames are statistically independent draws from the ensemble. Your job is to write a script that determines how many structures are needed for typical molecular properties to converge.

## What the script should do

Given one or more BioEmu output directories (each containing a set of .pdb files or an .xtc + topology), the script should:

1. Load all generated structures
2. For each of several common properties, compute the property value on subsets of increasing size and report when it stabilises

### Properties to test (minimum 3):

- **Radius of gyration (Rg)** — global shape descriptor. Use MDTraj or biopython to compute per-structure, track running mean and variance.
- **Per-residue RMSF** — backbone flexibility. Align all structures to a reference (first frame or an AF2 prediction) and compute per-residue C-alpha RMSF on cumulative subsets.
- **Contact probability** — fraction of frames where any two residues have C-beta distance < 8 Å. Track for a subset of residue pairs (e.g. residues close in sequence vs far in sequence, or a known contact from the native structure). Track convergence per-pair.

### Convergence criterion:

Use a sliding-window bootstrap:
- For sample sizes N = [10, 25, 50, 100, 200, 500, 1000, 2000, 5000, ... up to total available], take B=100 bootstrap resamples of size N.
- For each N, compute the mean and 95% CI of each property across bootstraps.
- Declare convergence when the CI width falls below a threshold (e.g. Rg: ±0.5 Å, RMSF per-residue: ±0.3 Å at 95% CI, contact probability: ±0.03 fraction) AND adding the next larger N changes the mean by less than the threshold.

### Output:

A plot (saved to `convergence_report.png`) with subplots per property showing:
- X-axis: number of samples
- Y-axis: property value with shaded 95% CI band
- A horizontal line / marker at the converged value
- A vertical dashed line at the "minimum needed" N for each property

Also print a summary table to stdout: `property | converged_value | min_samples_needed`

## Input format

The script should accept either:
- A directory of PDB files (`--pdb_dir path/`), all frames for the same protein
- OR an XTC + topology pair (`--traj path.xtc --top path.pdb/gro`)
- A sequence string (optional, `--sequence MKTA...` — for labelling)
- Number of bootstrap resamples (`--bootstrap 100`, default 100)
- CI thresholds as optional overrides

## Dependencies (install these)

```
pip install mdtraj numpy matplotlib scipy
```

BioEmu output PDBs are standard; MDTraj can load them directly.

## Testing

After writing the script, test it on a small BioEmu-generated ensemble (e.g. generate 100 structures of Chignolin `GYDPETGTWG` with BioEmu, or use any existing .pdb set with at least 200 frames). Verify:

- The plots render correctly
- The summary table is printed
- Rg converges faster than contact probabilities (this is expected — global properties converge with fewer samples than per-residue or pairwise ones)
- Run the script twice with different random seeds for bootstrap resampling — the "minimum needed" should be similar (within ~20%)

## Deliver

Write the script to `~/repos/bioemu_convergence/convergence.py` and a short test report showing it works on real data. The script must be self-contained and runnable with just the pip deps above plus a BioEmu output.