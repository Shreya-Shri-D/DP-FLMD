# DP-FLMD

Differentially Private Frequent Length-based Motif Discovery (DP-FLMD) for DNA sequence datasets.

This repository contains:
- A Python implementation of DP-FLMD.
- Dataset loaders for promoter, splice, FASTA, and synthetic centers datasets.
- Baseline (non-private) evaluation and DP-vs-baseline F1 benchmarking.
- Scripts to reproduce publication-style figures for parameter sweeps (`minsup`, `epsilon`, `xi`, and sample size `x`).

## Highlights

- Implements randomized-response style local privacy mechanism for motif support estimation.
- Supports configurable motif lengths, thresholds, and privacy budget.
- Benchmarks multiple datasets with reproducible seed-based evaluation.
- Exports metrics and preprocessing reports as CSV artifacts.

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

## Sample Outputs

### 1) Benchmark Metrics (`results/comparison/experiment_metrics.csv`)

```text
dataset,minsup,epsilon,xi,x,baseline_runtime,runtime_mean,runtime_std,f1_mean,f1_std,precision_mean,recall_mean
promoters,0.1,5.0,0.01,30,0.04893325,0.028945486000000006,0.002560542862130736,1.0,0.0,1.0,1.0
splice,0.1,5.0,0.01,1595,0.5044504999999999,1.1583569166666667,0.0036429376474760877,1.0,0.0,1.0,1.0
chr_un,0.1,5.0,0.01,312,0.036826500000000095,0.07055305533333318,0.00021586544390779212,1.0,0.0,1.0,1.0
chr_y,0.1,5.0,0.01,2599,0.16667520800000002,0.4163813196666671,0.0006343084286165374,1.0,0.0,1.0,1.0
centers,0.1,5.0,0.01,5000,2.8795192080000005,5.337517375,0.12527696028493035,1.0,0.0,1.0,1.0
```

### 2) Preprocessing Summary (`results/comparison/preprocessing_summary.csv`)

```text
dataset,source_records,loaded_records,dropped_records,min_len,max_len,avg_len,notes
promoters,106,106,0,57,57,57.0,parsed promoter sequences directly
splice,3190,3190,0,60,60,60.0,mapped IUPAC ambiguity to DNA and filtered len>=60
chr_un,622,622,0,50,50,50.0,windowed FASTA records with window_size=50
chr_y,2598,2598,0,100,100,100.0,windowed FASTA records with window_size=100
centers,1,10000,0,110,110,110.0,Centers file malformed/insufficient; generated 10000 synthetic len=110 sequences
```

## Notes

- Current outputs are from the configured default settings and selected seed counts.
- For tighter statistical stability, increase `--seeds` (for example, `100`) in figure and sweep scripts.
- Matplotlib is configured for non-interactive rendering and saves artifacts under `results/figures/`.

## License

Add a license file (`LICENSE`) before public release if required by your department or publication.
