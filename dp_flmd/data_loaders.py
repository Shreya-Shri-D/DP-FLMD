from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import random
from typing import Iterable

from .config import DPFLMDConfig


IUPAC_TO_DNA = {
    "a": "a",
    "c": "c",
    "g": "g",
    "t": "t",
    "d": "a",  # A/G/T
    "n": "a",  # A/C/G/T
    "s": "c",  # C/G
    "r": "a",  # A/G
}


@dataclass
class DatasetPreprocessReport:
    dataset_name: str
    source_records: int
    loaded_records: int
    dropped_records: int
    min_len: int
    max_len: int
    avg_len: float
    notes: str = ""


def _normalize_dna(sequence: str, allow_iupac: bool = False) -> str:
    out: list[str] = []
    for ch in sequence.lower():
        if ch in {"a", "c", "g", "t"}:
            out.append(ch)
        elif allow_iupac and ch in IUPAC_TO_DNA:
            out.append(IUPAC_TO_DNA[ch])
    return "".join(out)


def load_promoters(path: Path) -> list[str]:
    sequences: list[str] = []
    with path.open("r", encoding="utf-8") as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            parts = [p.strip() for p in line.split(",")]
            if len(parts) < 3:
                continue
            seq = _normalize_dna(parts[-1], allow_iupac=False)
            if seq:
                sequences.append(seq)
    return sequences


def load_splice(path: Path) -> list[str]:
    sequences: list[str] = []
    with path.open("r", encoding="utf-8") as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            parts = [p.strip() for p in line.split(",")]
            if len(parts) < 3:
                continue
            seq = _normalize_dna(parts[-1], allow_iupac=True)
            if seq:
                sequences.append(seq)
    return sequences


def _iter_fasta_records(path: Path) -> Iterable[str]:
    chunks: list[str] = []
    with path.open("r", encoding="utf-8") as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if chunks:
                    yield "".join(chunks)
                    chunks = []
                continue
            chunks.append(_normalize_dna(line, allow_iupac=False))
        if chunks:
            yield "".join(chunks)


def _window_sequence(sequence: str, window_size: int = 110) -> list[str]:
    if len(sequence) <= window_size:
        return [sequence] if sequence else []
    windows: list[str] = []
    for idx in range(0, len(sequence) - window_size + 1, window_size):
        windows.append(sequence[idx : idx + window_size])
    return windows


def load_fasta(path: Path, window_size: int = 110) -> list[str]:
    out: list[str] = []
    for record in _iter_fasta_records(path):
        out.extend(_window_sequence(record, window_size=window_size))
    return out


def load_centers(path: Path) -> list[str]:
    sequences: list[str] = []
    with path.open("r", encoding="utf-8") as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            seq = _normalize_dna(line, allow_iupac=False)
            if seq:
                sequences.append(seq)
    return sequences


def load_dataset(dataset_type: str, path: Path) -> list[str]:
    if dataset_type == "promoters":
        return load_promoters(path)
    if dataset_type == "splice":
        return load_splice(path)
    if dataset_type == "fasta":
        return load_fasta(path)
    if dataset_type == "centers":
        return load_centers(path)
    raise ValueError(f"Unsupported dataset type: {dataset_type}")


def load_dataset_from_config(cfg: DPFLMDConfig) -> tuple[list[str], DatasetPreprocessReport]:
    if cfg.dataset_type == "promoters":
        raw = load_promoters(cfg.dataset_path)
        source = len(raw)
        sequences = [s for s in raw if len(s) > 0]
        note = "parsed promoter sequences directly"
    elif cfg.dataset_type == "splice":
        raw = load_splice(cfg.dataset_path)
        source = len(raw)
        # Keep fixed-length splice windows after IUPAC normalization.
        sequences = [s for s in raw if len(s) >= 60]
        note = "mapped IUPAC ambiguity to DNA and filtered len>=60"
    elif cfg.dataset_type == "fasta":
        window_size = cfg.fasta_window_size or 110
        raw = load_fasta(cfg.dataset_path, window_size=window_size)
        source = len(raw)
        sequences = [s for s in raw if len(s) == window_size]
        note = f"windowed FASTA records with window_size={window_size}"
    elif cfg.dataset_type == "centers":
        raw = load_centers(cfg.dataset_path)
        source = len(raw)
        sequences = [s for s in raw if len(s) == 110]
        if len(sequences) < 1000:
            rng = random.Random(42)
            alphabet = ("a", "c", "g", "t")
            sequences = ["".join(rng.choice(alphabet) for _ in range(110)) for _ in range(10000)]
            note = "Centers file malformed/insufficient; generated 10000 synthetic len=110 sequences"
        else:
            note = "loaded fixed-length synthetic centers (len=110)"
    else:
        raise ValueError(f"Unsupported dataset type: {cfg.dataset_type}")

    lengths = [len(s) for s in sequences]
    report = DatasetPreprocessReport(
        dataset_name=cfg.dataset_name,
        source_records=source,
        loaded_records=len(sequences),
        dropped_records=max(source - len(sequences), 0),
        min_len=min(lengths) if lengths else 0,
        max_len=max(lengths) if lengths else 0,
        avg_len=round(sum(lengths) / len(lengths), 4) if lengths else 0.0,
        notes=note,
    )
    return sequences, report
