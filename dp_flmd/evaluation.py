from __future__ import annotations

import statistics
import time
from dataclasses import dataclass

from .config import DNA_ALPHABET, DPFLMDConfig
from .algorithm import run_dp_flmd
from .mining_utils import calculate_consolidated_frequencies, generate_candidates, support_ratio


@dataclass
class BaselineResult:
    top_motifs: list[tuple[str, float]]
    runtime_seconds: float


@dataclass
class MetricsResult:
    precision: float
    recall: float
    f1: float


def run_non_private_baseline(sequences: list[str], cfg: DPFLMDConfig) -> BaselineResult:
    start = time.perf_counter()
    frequent_prev: set[str] = set()
    all_frequent: set[str] = set()
    support_map: dict[str, float] = {}

    for length_l in range(cfg.l_min, cfg.l_max + 1):
        candidates, _ = generate_candidates(frequent_prev, cfg.l_min, length_l, DNA_ALPHABET)
        frequent_curr: set[str] = set()
        for candidate in candidates:
            supp = support_ratio(sequences, candidate)
            if supp >= cfg.minsup:
                frequent_curr.add(candidate)
                support_map[candidate] = supp
        frequent_prev = frequent_curr
        all_frequent.update(frequent_curr)
        if not frequent_curr:
            break

    top_motifs = calculate_consolidated_frequencies(
        all_frequent,
        support_map,
        cfg.l_min,
        cfg.l_max,
        cfg.delta,
        cfg.top_motifs_k,
    )
    return BaselineResult(top_motifs=top_motifs, runtime_seconds=time.perf_counter() - start)


def compute_f1(predicted: list[tuple[str, float]], expected: list[tuple[str, float]]) -> MetricsResult:
    pred = {motif for motif, _ in predicted}
    exp = {motif for motif, _ in expected}
    tp = len(pred & exp)
    fp = len(pred - exp)
    fn = len(exp - pred)

    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = (2 * precision * recall / (precision + recall)) if (precision + recall) else 0.0
    return MetricsResult(precision=precision, recall=recall, f1=f1)


def run_seeded_dp_experiment(
    sequences: list[str],
    cfg: DPFLMDConfig,
    baseline: BaselineResult,
    seeds: list[int],
) -> dict[str, float]:
    runtimes: list[float] = []
    f1s: list[float] = []
    precisions: list[float] = []
    recalls: list[float] = []

    for seed in seeds:
        result = run_dp_flmd(sequences, cfg, seed=seed)
        metrics = compute_f1(result.top_motifs, baseline.top_motifs)
        runtimes.append(result.runtime_seconds)
        f1s.append(metrics.f1)
        precisions.append(metrics.precision)
        recalls.append(metrics.recall)

    return {
        "runtime_mean": statistics.mean(runtimes) if runtimes else 0.0,
        "runtime_std": statistics.pstdev(runtimes) if len(runtimes) > 1 else 0.0,
        "f1_mean": statistics.mean(f1s) if f1s else 0.0,
        "f1_std": statistics.pstdev(f1s) if len(f1s) > 1 else 0.0,
        "precision_mean": statistics.mean(precisions) if precisions else 0.0,
        "recall_mean": statistics.mean(recalls) if recalls else 0.0,
    }
