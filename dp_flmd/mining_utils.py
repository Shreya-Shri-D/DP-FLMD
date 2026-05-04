from __future__ import annotations

from collections import defaultdict
from itertools import product
from typing import Iterable


def contains_substring(sequence: str, pattern: str) -> bool:
    return pattern in sequence


def hamming_distance(left: str, right: str) -> int:
    if len(left) != len(right):
        raise ValueError("Hamming distance requires equal length strings.")
    return sum(1 for a, b in zip(left, right) if a != b)


def all_kmers(alphabet: Iterable[str], k: int) -> list[str]:
    if k <= 0:
        return [""]
    return ["".join(chars) for chars in product(alphabet, repeat=k)]


def generate_candidates(
    prev_frequent: set[str],
    l_min: int,
    length_l: int,
    alphabet: Iterable[str],
) -> tuple[set[str], set[str]]:
    alpha = list(alphabet)
    if length_l == l_min:
        prefixes = set(all_kmers(alpha, max(l_min - 1, 0)))
    else:
        prefixes = prev_frequent

    candidates: set[str] = set()
    merged_candidates: set[str] = set()
    alpha_concat = "".join(alpha)
    for p in prefixes:
        merged_candidates.add(p + alpha_concat)
        for ch in alpha:
            candidates.add(p + ch)
    return candidates, merged_candidates


def support_count(sequences: list[str], pattern: str) -> int:
    return sum(1 for seq in sequences if contains_substring(seq, pattern))


def support_ratio(sequences: list[str], pattern: str) -> float:
    if not sequences:
        return 0.0
    return support_count(sequences, pattern) / len(sequences)


def calculate_consolidated_frequencies(
    frequent_patterns: set[str],
    support_map: dict[str, float],
    min_len: int,
    max_len: int,
    delta: int,
    top_k: int,
) -> list[tuple[str, float]]:
    grouped: dict[int, list[str]] = defaultdict(list)
    for pattern in frequent_patterns:
        grouped[len(pattern)].append(pattern)

    consolidated: dict[str, float] = {}
    for l in range(min_len, max_len + 1):
        motifs = grouped.get(l, [])
        for p1 in motifs:
            score = support_map.get(p1, 0.0)
            for p2 in motifs:
                if p1 == p2:
                    continue
                if hamming_distance(p1, p2) <= delta:
                    score += support_map.get(p2, 0.0)
            consolidated[p1] = score

    return sorted(consolidated.items(), key=lambda x: x[1], reverse=True)[:top_k]
