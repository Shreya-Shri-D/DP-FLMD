from __future__ import annotations

import math
import random
import time
from dataclasses import dataclass

from .config import DNA_ALPHABET, DPFLMDConfig
from .mining_utils import calculate_consolidated_frequencies, generate_candidates, support_ratio


@dataclass
class DPFLMDResult:
    frequent_patterns: set[str]
    support_map: dict[str, float]
    top_motifs: list[tuple[str, float]]
    runtime_seconds: float


def randomized_response(true_bit: int, epsilon: float, rng: random.Random) -> int:
    eta = 1.0 / (1.0 + math.exp(epsilon))
    keep = rng.random() < (1.0 - eta)
    return true_bit if keep else 1 - true_bit


def _threshold_theta(minsup: float, epsilon: float, x: int, xi: float) -> float:
    eta = 1.0 / (1.0 + math.exp(epsilon))
    correction = math.sqrt(max(0.0, -math.log(max(xi, 1e-12)) / (2.0 * max(x, 1))))
    # Formula aligned to the paper description in the provided plan.
    return minsup + eta - 2.0 * minsup * eta + correction


def _participant_response(sequence: str, pattern: str, epsilon: float, rng: random.Random) -> int:
    true_bit = 1 if pattern in sequence else 0
    return randomized_response(true_bit, epsilon, rng)


def _sample_clients(sequences: list[str], sample_size_x: int, rng: random.Random) -> list[str]:
    if not sequences: 
        return []
    x = min(sample_size_x, len(sequences))
    return rng.sample(sequences, x)


def run_dp_flmd(sequences: list[str], cfg: DPFLMDConfig, seed: int = 42) -> DPFLMDResult:
    start = time.perf_counter()
    rng = random.Random(seed)
    frequent_prev: set[str] = set()
    all_frequent: set[str] = set()
    support_map: dict[str, float] = {}

    theta = _threshold_theta(cfg.minsup, cfg.epsilon, cfg.sample_size_x, cfg.xi)

    for length_l in range(cfg.l_min, cfg.l_max + 1):
        candidates, merged = generate_candidates(frequent_prev, cfg.l_min, length_l, DNA_ALPHABET)
        if not candidates:
            frequent_prev = set()
            continue

        sampled_clients = _sample_clients(sequences, cfg.sample_size_x, rng)
        if not sampled_clients:
            break

        response_counts: dict[str, int] = {candidate: 0 for candidate in candidates}
        for merged_pattern in merged:
            prefix = merged_pattern[:-len(DNA_ALPHABET)]
            suffixes = list(DNA_ALPHABET)
            for client_seq in sampled_clients:
                pos = client_seq.find(prefix) if prefix else 0
                if pos >= 0:
                    # Query each implied suffix starting from the next position.
                    local_substring = client_seq[pos + len(prefix) :]
                    for s in suffixes:
                        candidate = prefix + s
                        response_counts[candidate] += _participant_response(
                            local_substring, s, cfg.epsilon, rng
                        )
                else:
                    # Prefix not found branch: send randomized bits around 0.
                    for s in suffixes:
                        candidate = prefix + s
                        response_counts[candidate] += randomized_response(0, cfg.epsilon, rng)

        frequent_curr: set[str] = set()
        for candidate, noisy_ones in response_counts.items():
            noisy_ratio = noisy_ones / len(sampled_clients)
            if noisy_ratio >= theta:
                frequent_curr.add(candidate)
                support_map[candidate] = support_ratio(sequences, candidate)

        frequent_prev = frequent_curr
        all_frequent.update(frequent_curr)
        if not frequent_curr:
            break

    top_motifs = calculate_consolidated_frequencies(
        frequent_patterns=all_frequent,
        support_map=support_map,
        min_len=cfg.l_min,
        max_len=cfg.l_max,
        delta=cfg.delta,
        top_k=cfg.top_motifs_k,
    )

    runtime = time.perf_counter() - start
    return DPFLMDResult(
        frequent_patterns=all_frequent,
        support_map=support_map,
        top_motifs=top_motifs,
        runtime_seconds=runtime,
    )
