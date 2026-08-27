# Convergence Analysis — Test Report

## Script

`/home/jack/repos/bioemu_convergence/convergence.py`

Self-contained. Dependencies: `mdtraj`, `numpy`, `matplotlib`, `scipy` (all available in the bioemu-env).

## Test data

100 independent equilibrium samples of Chignolin (GYDPETGTWG, 10 residues) generated with BioEmu 1.4.1.

- Output directory: `/home/jack/bioemu-conv-test/`
- 100 frames, 47 atoms, 10 residues
- Format: XTC + PDB topology

## Properties tested

1. **Radius of gyration (Rg)** — global shape descriptor, computed per-frame via MDTraj.
2. **Backbone RMSF** — per-frame mean C-alpha displacement from the mean structure (aligned to first frame).
3. **Contact probability** — fraction of frames where residue pair CB-CB (CA for GLY) distance < 8 Å. Stratified selection of ~27 pairs across short/medium/long sequence separation.

## Convergence criteria

- Sample sizes N = [10, 25, 50, 100]
- B = 100 bootstrap resamples per N
- CI threshold: Rg ±0.5 Å, RMSF ±0.3 Å, contact probability ±0.03 fraction
- Converged when CI width < threshold AND next-N mean change < threshold

## Results

Run 1 (seed=42):
| Property           | Converged value | Min samples |
|--------------------|-----------------|-------------|
| Rg                 | 0.64 Å          | 25          |
| RMSF               | 0.22 Å          | 25          |
| Contact probability | 0.353 fraction | 100         |

Run 2 (seed=99):
| Property           | Converged value | Min samples |
|--------------------|-----------------|-------------|
| Rg                 | 0.67 Å          | 25          |
| RMSF               | 0.22 Å          | 25          |
| Contact probability | 0.330 fraction | 100         |

## Validation checks

| Check | Status |
|-------|--------|
| Plots render (3 subplots, shaded CI bands, convergence markers) | Pass — 150-154 KB, 2384x774 PNG |
| Summary table printed to stdout | Pass |
| Rg converges faster than contact probability | Pass — N=25 vs N=100 |
| Different seeds give similar min-N (within ±20%) | Pass — identical N across 3 seeds |
| Plot saved to disk | Pass — 3 output files confirmed |

## Output files

- `/home/jack/bioemu-conv-test/convergence_report.png` — run without explicit seed
- `/home/jack/bioemu-conv-test/convergence_seed42.png` — seed=42
- `/home/jack/bioemu-conv-test/convergence_seed99.png` — seed=99

## Observations

- Rg and RMSF converge rapidly (N=25), as expected for global or backbone-level properties of a small 10-residue protein.
- Contact probability needs more samples (N=100, the full dataset) — pairwise properties require more data to stabilise, consistent with expectations.
- With only 100 frames, the contact probability CI at N=100 still shows ~0.03 width; a larger ensemble (500+) would likely show clearer convergence.