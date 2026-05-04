# Privacy-Preserving Federated Discovery framework for DNA Motifs

DNA motif discovery is a key problem in gene research because it helps uncover transcription factor binding patterns that regulate gene expression. Real-world progress is limited by data silos across institutions and by the sensitive nature of genomic data, which makes centralized sharing risky. DP-FLMD addresses this with a federated, privacy-preserving pipeline that combines communication-aware sampling and differential privacy to deliver accurate and efficient motif mining.

## Highlights

- Federated setting for collaborative motif discovery without sharing raw DNA records.
- Differential privacy integration for mathematically grounded privacy protection.
- Communication-efficient strategy with sampling to reduce federated overhead.
- Reproducible benchmarking and publication-style figure generation.

## Project Structure

- `dp_flmd/` - core package (`algorithm.py`, `evaluation.py`, `data_loaders.py`, configs and utilities)
- `scripts/run_experiment.py` - CLI for grid experiments over `minsup`, `epsilon`, `xi`, `x`
- `scripts/benchmark_datasets.py` - one-pass benchmark across configured datasets
- `scripts/build_figures.py` - generates publication-style figures and sweep CSVs
- `data/raw/` - raw input datasets
- `results/comparison/` - dataset-level summary CSV outputs
- `results/figures/` - sweep metrics and rendered figures

## Installation

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Quick Start

Run dataset-level benchmark:

```bash
python scripts/benchmark_datasets.py
```

Run custom experiment sweep:

```bash
python scripts/run_experiment.py \
  --dataset promoters \
  --seeds 3 \
  --minsup-list 0.1,0.2 \
  --epsilon-list 2,5,10 \
  --xi-list 0.1,0.01 \
  --x-list 30 \
  --output-csv results/comparison/custom_sweep.csv
```

Generate publication-style figures:

```bash
python scripts/build_figures.py --seeds 20
```

## Output Figures

### Runtime analysis

![Runtime analysis](results/figures/figure_03_runtime_vs_minsup.png)

### F1 score performance

![F1 score performance](results/figures/figure_04_f1_vs_minsup.png)
