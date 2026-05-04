"""CLI for grid search over minsup, ε, ξ, and sample size (``scripts/run_experiment.py``)."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from dp_flmd.config import DATASET_CONFIGS, DPFLMDConfig
from dp_flmd.data_loaders import load_dataset_from_config
from dp_flmd.evaluation import run_non_private_baseline, run_seeded_dp_experiment


def _clone_cfg(cfg: DPFLMDConfig, **updates: object) -> DPFLMDConfig:
    data = cfg.__dict__.copy()
    data.update(updates)
    return DPFLMDConfig(**data)


def _parse_list(raw: str, cast) -> list:
    return [cast(x.strip()) for x in raw.split(",") if x.strip()]


def main() -> None:
    parser = argparse.ArgumentParser(description="Run DP-FLMD experiments.")
    parser.add_argument("--dataset", choices=sorted(DATASET_CONFIGS.keys()), default="promoters")
    parser.add_argument("--seeds", type=int, default=1, help="How many random seeds to run.")
    parser.add_argument("--minsup-list", default="0.1")
    parser.add_argument("--epsilon-list", default="5.0")
    parser.add_argument("--xi-list", default="0.01")
    parser.add_argument("--x-list", default="")
    parser.add_argument("--output-csv", default="")
    args = parser.parse_args()

    base_cfg = DATASET_CONFIGS[args.dataset]
    sequences, preprocess_report = load_dataset_from_config(base_cfg)
    if not sequences:
        raise RuntimeError(f"No sequences loaded from: {base_cfg.dataset_path}")
    print(
        f"preprocess dataset={preprocess_report.dataset_name} "
        f"source={preprocess_report.source_records} loaded={preprocess_report.loaded_records} "
        f"dropped={preprocess_report.dropped_records} len_avg={preprocess_report.avg_len}"
    )

    baseline = run_non_private_baseline(sequences, base_cfg)
    minsup_values = _parse_list(args.minsup_list, float)
    epsilon_values = _parse_list(args.epsilon_list, float)
    xi_values = _parse_list(args.xi_list, float)
    x_values = _parse_list(args.x_list, int) if args.x_list else [base_cfg.sample_size_x]
    seeds = list(range(args.seeds))

    rows: list[dict[str, float | int | str]] = []
    for minsup in minsup_values:
        for epsilon in epsilon_values:
            for xi in xi_values:
                for sample_x in x_values:
                    cfg = _clone_cfg(
                        base_cfg,
                        minsup=minsup,
                        epsilon=epsilon,
                        xi=xi,
                        sample_size_x=sample_x,
                    )
                    metrics = run_seeded_dp_experiment(sequences, cfg, baseline, seeds=seeds)
                    row = {
                        "dataset": cfg.dataset_name,
                        "minsup": minsup,
                        "epsilon": epsilon,
                        "xi": xi,
                        "x": sample_x,
                        "baseline_runtime": baseline.runtime_seconds,
                        **metrics,
                    }
                    rows.append(row)
                    print(
                        f"dataset={cfg.dataset_name} minsup={minsup} eps={epsilon} xi={xi} x={sample_x} "
                        f"f1={metrics['f1_mean']:.4f} runtime={metrics['runtime_mean']:.4f}s"
                    )

    if args.output_csv:
        output_path = Path(args.output_csv)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        with output_path.open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
        print(f"Saved results to {output_path}")


if __name__ == "__main__":
    main()
