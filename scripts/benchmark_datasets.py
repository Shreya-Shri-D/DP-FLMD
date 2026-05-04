"""Run DP-FLMD once per dataset and write comparison CSVs (``scripts/benchmark_datasets.py``)."""

from __future__ import annotations

import csv
from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from dp_flmd.config import DATASET_CONFIGS
from dp_flmd.data_loaders import DatasetPreprocessReport, load_dataset_from_config
from dp_flmd.evaluation import run_non_private_baseline, run_seeded_dp_experiment


def _report_to_row(report: DatasetPreprocessReport) -> dict[str, object]:
    return {
        "dataset": report.dataset_name,
        "source_records": report.source_records,
        "loaded_records": report.loaded_records,
        "dropped_records": report.dropped_records,
        "min_len": report.min_len,
        "max_len": report.max_len,
        "avg_len": report.avg_len,
        "notes": report.notes,
    }


def main() -> None:
    seeds = [0, 1, 2]
    output_dir = PROJECT_ROOT / "results" / "comparison"
    output_dir.mkdir(parents=True, exist_ok=True)
    preprocess_csv = output_dir / "preprocessing_summary.csv"
    metrics_csv = output_dir / "experiment_metrics.csv"

    preprocess_rows: list[dict[str, object]] = []
    metric_rows: list[dict[str, object]] = []

    for dataset_name in ["promoters", "splice", "chr_un", "chr_y", "centers"]:
        cfg = DATASET_CONFIGS[dataset_name]
        sequences, report = load_dataset_from_config(cfg)
        preprocess_rows.append(_report_to_row(report))

        baseline = run_non_private_baseline(sequences, cfg)
        metrics = run_seeded_dp_experiment(sequences, cfg, baseline, seeds=seeds)
        metric_rows.append(
            {
                "dataset": dataset_name,
                "minsup": cfg.minsup,
                "epsilon": cfg.epsilon,
                "xi": cfg.xi,
                "x": cfg.sample_size_x,
                "baseline_runtime": baseline.runtime_seconds,
                **metrics,
            }
        )
        print(
            f"{dataset_name}: loaded={report.loaded_records} avg_len={report.avg_len} "
            f"f1={metrics['f1_mean']:.4f} runtime={metrics['runtime_mean']:.4f}s"
        )

    with preprocess_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(preprocess_rows[0].keys()))
        writer.writeheader()
        writer.writerows(preprocess_rows)

    with metrics_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(metric_rows[0].keys()))
        writer.writeheader()
        writer.writerows(metric_rows)

    print(f"Saved preprocessing summary: {preprocess_csv}")
    print(f"Saved dataset comparison: {metrics_csv}")


if __name__ == "__main__":
    main()
