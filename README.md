# BioEmu Local Test

Local evaluation of [Microsoft BioEmu](https://github.com/microsoft/bioemu) — a deep generative model for equilibrium protein structure ensembles.

## Contents

- `bioemu-test/` — Initial BioEmu sample outputs (small test runs)
- `bioemu-conv-test/` — Convergence analysis test outputs
- `bioemu_convergence/` — Convergence analysis toolkit
  - `convergence.py` — Bootstrap convergence analysis for structural ensembles (Rg, RMSF, contact probabilities)
  - `benchmark_length.py` — Benchmarks BioEmu sampling time vs sequence length
  - `bioemu2mae.py` — Converts BioEmu XTC trajectories to Schrödinger Maestro (.mae) format

## Requirements

- `pip install mdtraj numpy matplotlib scipy`
- BioEmu environment (`pip install bioemu`)
- (Optional) Schrödinger Maestro for `.mae` conversion

## Usage

```bash
# Convergence analysis
python bioemu_convergence/convergence.py --traj samples.xtc --top topology.pdb --sequence GYDPETGTWG

# Benchmark sequence lengths
python bioemu_convergence/benchmark_length.py
```