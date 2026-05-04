from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


DNA_ALPHABET = ("a", "c", "g", "t")


@dataclass(frozen=True)
class DPFLMDConfig:
    dataset_name: str
    dataset_path: Path
    dataset_type: str
    l_min: int
    l_max: int
    minsup: float
    delta: int
    xi: float
    epsilon: float
    sample_size_x: int
    top_motifs_k: int
    num_round_seeds: int = 1
    fasta_window_size: int | None = None


def _project_root() -> Path:
    """Repository root (parent of the ``dp_flmd`` package)."""
    return Path(__file__).resolve().parent.parent


_DATA_RAW: Path = _project_root() / "data" / "raw"

DATASET_CONFIGS = {
    "promoters": DPFLMDConfig(
        dataset_name="promoters",
        dataset_path=_DATA_RAW / "promoters_uci.data",
        dataset_type="promoters",
        l_min=1,
        l_max=4,
        minsup=0.1,
        delta=1,
        xi=0.01,
        epsilon=5.0,
        sample_size_x=30,
        top_motifs_k=30,
    ),
    "splice": DPFLMDConfig(
        dataset_name="splice",
        dataset_path=_DATA_RAW / "splice_uci.data",
        dataset_type="splice",
        l_min=1,
        l_max=5,
        minsup=0.1,
        delta=1,
        xi=0.01,
        epsilon=5.0,
        sample_size_x=1595,
        top_motifs_k=30,
    ),
    "chr_un": DPFLMDConfig(
        dataset_name="chr_un",
        dataset_path=_DATA_RAW / "chrUn_MU069435v1.fa",
        dataset_type="fasta",
        l_min=1,
        l_max=4,
        minsup=0.1,
        delta=1,
        xi=0.01,
        epsilon=5.0,
        sample_size_x=312,
        top_motifs_k=30,
        fasta_window_size=50,
    ),
    "chr_y": DPFLMDConfig(
        dataset_name="chr_y",
        dataset_path=_DATA_RAW / "chrY_JH584301v1_random.fa",
        dataset_type="fasta",
        l_min=1,
        l_max=4,
        minsup=0.1,
        delta=1,
        xi=0.01,
        epsilon=5.0,
        sample_size_x=2599,
        top_motifs_k=30,
        fasta_window_size=100, 
    ),
    "centers": DPFLMDConfig(
        dataset_name="centers",
        dataset_path=_DATA_RAW / "centers.txt",
        dataset_type="centers",
        l_min=1,
        l_max=5,
        minsup=0.1,
        delta=1,
        xi=0.01,
        epsilon=5.0,
        sample_size_x=5000,
        top_motifs_k=30,
    ),
}
