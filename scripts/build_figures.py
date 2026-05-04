#!/usr/bin/env python3
"""
Build publication-style figures for DP-FLMD (``scripts/build_figures.py``):
  Fig. 3 — Runtime vs minsup (all datasets, Table I: ε=3, x=|D|/2)
  Fig. 4 — F1 vs minsup (same)
  Fig. 5 — F1 vs minsup for ξ ∈ {0.1, 0.01, 0.001} (2×3 subplots)
  Fig. 6 — F1 vs minsup for ε ∈ {2,3,5,10} (2×3 subplots)
  Fig. 7 — F1 vs minsup for x ∈ {|D|, 2|D|/3, |D|/2, |D|/10} (2×3 subplots)

Data curves depend on this implementation and preprocessing; styling matches the paper
(axes limits, tick positions, markers, colors, subplot layout).

Default ``--seeds`` is modest so a full run finishes in reasonable time; figures are written
after each sweep completes. Use ``--seeds 100`` to match the paper’s Monte Carlo count, or
``--quick`` for a 5-seed smoke test.

Outputs default to ``results/figures/`` with CSV names like ``metrics_*_sweep*.csv`` and
PNGs ``figure_03_*.png`` … ``figure_07_*.png``.
"""
from __future__ import annotations

import argparse
import csv
import os
import random
import sys
from dataclasses import replace
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

_MPL_CFG = PROJECT_ROOT / ".mplconfig"
_MPL_CFG.mkdir(exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(_MPL_CFG))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from dp_flmd.config import DATASET_CONFIGS, DPFLMDConfig
from dp_flmd.data_loaders import load_dataset_from_config
from dp_flmd.evaluation import run_non_private_baseline, run_seeded_dp_experiment
from dp_flmd.publication_style import (
    FIG34_LINE_STYLES,
    FIG5_XI_STYLES,
    FIG5_XI_VALUES,
    FIG6_EPSILONS,
    FIG6_EPS_STYLES,
    FIG7_X_FRACTIONS,
    FIG7_X_STYLES,
    MINSUP_VALUES,
    PAPER_DATASET_ORDER,
    PAPER_L_MAX,
    SUBPLOT_TITLES,
    TABLE_I_DELTA,
    TABLE_I_EPSILON,
    TABLE_I_TOP_MOTIFS_N,
    TABLE_I_XI,
)

# Default artifact names under --output-dir
CSV_MINSUP_SWEEP = "metrics_minsup_sweep_runtime_f1.csv"
CSV_XI_SWEEP = "metrics_xi_sweep_f1.csv"
CSV_EPSILON_SWEEP = "metrics_epsilon_sweep_f1.csv"
CSV_SAMPLE_FRACTION_SWEEP = "metrics_sample_fraction_sweep_f1.csv"
FIG03_RUNTIME_VS_MINSUP = "figure_03_runtime_vs_minsup.png"
FIG04_F1_VS_MINSUP = "figure_04_f1_vs_minsup.png"
FIG05_F1_VS_MINSUP_XI = "figure_05_f1_vs_minsup_xi.png"
FIG06_F1_VS_MINSUP_EPSILON = "figure_06_f1_vs_minsup_epsilon.png"
FIG07_F1_VS_MINSUP_SAMPLE = "figure_07_f1_vs_minsup_sample_fraction.png"
DEFAULT_FIGURES_DIR = PROJECT_ROOT / "results" / "figures"

# Very large corpora (e.g. synthetic centers) dominate runtime; cap for figure sweeps only.
_FIGURE_SEQUENCE_CAP = 4000
_FIGURE_SUBSAMPLE_SEED = 42


def _xs_positions() -> list[float]:
    return [float(i) for i in range(len(MINSUP_VALUES))]


def _x_fraction_key(frac: float) -> str:
    return f"{frac:.12g}"


# Keeps markers visible when lines cross (high contrast on busy plots)
_MARKER_EDGE = "white"
_MARKER_EDGewidth = 1.15

# Extra space so first/last x positions and y extrema are not clipped by axes bbox
_F1_YLIM = (-0.07, 1.07)
_F1_YTICKS = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)
_XLIM_PAD = 0.5  # half-width beyond first/last category index
_SAVE_PAD_INCHES = 0.45


def _minsup_xlim() -> tuple[float, float]:
    n = len(MINSUP_VALUES)
    return (-_XLIM_PAD, float(n - 1) + _XLIM_PAD)


def _style_f1_axes(ax) -> None:
    ax.set_ylim(*_F1_YLIM)
    ax.set_yticks(list(_F1_YTICKS))
    ax.set_xlim(*_minsup_xlim())


def _runtime_y_limits(values: list[float]) -> tuple[float, float]:
    """Y-axis span for runtime plot: fit all series (e.g. slow Centers) with headroom."""
    if not values:
        return (-0.15, 3.25)
    hi = max(values)
    lo = min(min(values), 0.0)
    if hi <= 0 and lo >= 0:
        return (-0.15, 3.25)
    pad_top = max(hi * 0.12, 0.2)
    pad_bottom = max(abs(lo) * 0.08, 0.08) if lo < 0 else min(hi * 0.06, 0.35)
    ymax = hi + pad_top
    ymin = lo - pad_bottom
    if ymax <= ymin:
        ymax = ymin + 0.5
    return (ymin, ymax)


def _style_runtime_axes(ax, runtime_values: list[float]) -> None:
    ax.set_ylim(*_runtime_y_limits(runtime_values))
    ax.set_xlim(*_minsup_xlim())
    ax.yaxis.set_major_locator(MaxNLocator(nbins=8, min_n_ticks=5))


def _load_sequences(
    datasets: tuple[str, ...],
    *,
    sequence_cap: int | None = _FIGURE_SEQUENCE_CAP,
) -> dict[str, tuple[list[str], DPFLMDConfig]]:
    out: dict[str, tuple[list[str], DPFLMDConfig]] = {}
    for name in datasets:
        cfg = DATASET_CONFIGS[name]
        seqs, _ = load_dataset_from_config(cfg)
        if not seqs:
            raise RuntimeError(f"No sequences for {name}")
        n0 = len(seqs)
        if sequence_cap is not None and n0 > sequence_cap:
            rng = random.Random(_FIGURE_SUBSAMPLE_SEED)
            seqs = rng.sample(seqs, sequence_cap)
            print(
                f"  {name}: subsampled {n0} → {sequence_cap} sequences for figure sweeps (runtime).",
                flush=True,
            )
        out[name] = (seqs, cfg)
    return out


def _paper_cfg(
    base: DPFLMDConfig,
    sequences: list[str],
    *,
    minsup: float,
    epsilon: float,
    sample_size_x: int,
    l_max: int,
    xi: float = TABLE_I_XI,
) -> DPFLMDConfig:
    n = len(sequences)
    x = max(1, min(sample_size_x, n))
    return replace(
        base,
        minsup=minsup,
        epsilon=epsilon,
        xi=xi,
        delta=TABLE_I_DELTA,
        top_motifs_k=TABLE_I_TOP_MOTIFS_N,
        l_max=l_max,
        sample_size_x=x,
    )


def collect_fig3_fig4(
    data: dict[str, tuple[list[str], DPFLMDConfig]],
    seeds: list[int],
    datasets: tuple[str, ...],
) -> list[dict]:
    rows: list[dict] = []
    for name in datasets:
        seqs, base = data[name]
        l_max = PAPER_L_MAX[name]
        x_half = max(1, len(seqs) // 2)
        for ms in MINSUP_VALUES:
            cfg = _paper_cfg(
                base,
                seqs,
                minsup=ms,
                epsilon=TABLE_I_EPSILON,
                sample_size_x=x_half,
                l_max=l_max,
            )
            baseline = run_non_private_baseline(seqs, cfg)
            m = run_seeded_dp_experiment(seqs, cfg, baseline, seeds=seeds)
            rows.append(
                {
                    "dataset": name,
                    "minsup": ms,
                    "epsilon": TABLE_I_EPSILON,
                    "x": x_half,
                    "f1_mean": m["f1_mean"],
                    "f1_std": m["f1_std"],
                    "runtime_mean": m["runtime_mean"],
                    "runtime_std": m["runtime_std"],
                }
            )
    return rows


def collect_fig5(
    data: dict[str, tuple[list[str], DPFLMDConfig]],
    seeds: list[int],
    datasets: tuple[str, ...],
) -> list[dict]:
    rows: list[dict] = []
    for name in datasets:
        seqs, base = data[name]
        l_max = PAPER_L_MAX[name]
        x_half = max(1, len(seqs) // 2)
        for ms in MINSUP_VALUES:
            cfg_baseline = _paper_cfg(
                base,
                seqs,
                minsup=ms,
                epsilon=TABLE_I_EPSILON,
                sample_size_x=x_half,
                l_max=l_max,
                xi=TABLE_I_XI,
            )
            baseline = run_non_private_baseline(seqs, cfg_baseline)
            for xi in FIG5_XI_VALUES:
                cfg = _paper_cfg(
                    base,
                    seqs,
                    minsup=ms,
                    epsilon=TABLE_I_EPSILON,
                    sample_size_x=x_half,
                    l_max=l_max,
                    xi=xi,
                )
                m = run_seeded_dp_experiment(seqs, cfg, baseline, seeds=seeds)
                rows.append(
                    {
                        "dataset": name,
                        "minsup": ms,
                        "xi": xi,
                        "epsilon": TABLE_I_EPSILON,
                        "x": x_half,
                        "f1_mean": m["f1_mean"],
                        "runtime_mean": m["runtime_mean"],
                    }
                )
    return rows


def collect_fig6(
    data: dict[str, tuple[list[str], DPFLMDConfig]],
    seeds: list[int],
    datasets: tuple[str, ...],
) -> list[dict]:
    rows: list[dict] = []
    for name in datasets:
        seqs, base = data[name]
        l_max = PAPER_L_MAX[name]
        x_half = max(1, len(seqs) // 2)
        for ms in MINSUP_VALUES:
            cfg_baseline = _paper_cfg(
                base,
                seqs,
                minsup=ms,
                epsilon=TABLE_I_EPSILON,
                sample_size_x=x_half,
                l_max=l_max,
            )
            baseline = run_non_private_baseline(seqs, cfg_baseline)
            for eps in FIG6_EPSILONS:
                cfg = _paper_cfg(
                    base,
                    seqs,
                    minsup=ms,
                    epsilon=eps,
                    sample_size_x=x_half,
                    l_max=l_max,
                )
                m = run_seeded_dp_experiment(seqs, cfg, baseline, seeds=seeds)
                rows.append(
                    {
                        "dataset": name,
                        "minsup": ms,
                        "epsilon": eps,
                        "x": x_half,
                        "f1_mean": m["f1_mean"],
                        "runtime_mean": m["runtime_mean"],
                    }
                )
    return rows


def collect_fig7(
    data: dict[str, tuple[list[str], DPFLMDConfig]],
    seeds: list[int],
    datasets: tuple[str, ...],
) -> list[dict]:
    rows: list[dict] = []
    for name in datasets:
        seqs, base = data[name]
        l_max = PAPER_L_MAX[name]
        n = len(seqs)
        for ms in MINSUP_VALUES:
            cfg_baseline = _paper_cfg(
                base,
                seqs,
                minsup=ms,
                epsilon=TABLE_I_EPSILON,
                sample_size_x=max(1, n // 2),
                l_max=l_max,
            )
            baseline = run_non_private_baseline(seqs, cfg_baseline)
            for frac in FIG7_X_FRACTIONS:
                sample_x = max(1, int(round(n * frac)))
                sample_x = min(sample_x, n)
                cfg = _paper_cfg(
                    base,
                    seqs,
                    minsup=ms,
                    epsilon=TABLE_I_EPSILON,
                    sample_size_x=sample_x,
                    l_max=l_max,
                )
                m = run_seeded_dp_experiment(seqs, cfg, baseline, seeds=seeds)
                rows.append(
                    {
                        "dataset": name,
                        "minsup": ms,
                        "x_fraction": _x_fraction_key(frac),
                        "x_sample": sample_x,
                        "f1_mean": m["f1_mean"],
                        "runtime_mean": m["runtime_mean"],
                    }
                )
    return rows


def _write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def _read_fig34_csv(path: Path) -> dict[str, dict[float, dict]]:
    """dataset -> minsup -> row"""
    by_ds: dict[str, dict[float, dict]] = {d: {} for d in PAPER_DATASET_ORDER}
    if not path.exists():
        return by_ds
    with path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            ds = row["dataset"]
            ms = float(row["minsup"])
            by_ds.setdefault(ds, {})[ms] = row
    return by_ds


def _read_fig5_csv(path: Path) -> dict[str, dict[float, dict[float, dict]]]:
    """dataset -> xi -> minsup -> row"""
    out: dict[str, dict[float, dict[float, dict]]] = {}
    if not path.exists():
        return out
    with path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            ds = row["dataset"]
            xi = float(row["xi"])
            ms = float(row["minsup"])
            out.setdefault(ds, {}).setdefault(xi, {})[ms] = row
    return out


def _read_fig6_csv(path: Path) -> dict[str, dict[float, dict[float, dict]]]:
    """dataset -> epsilon -> minsup -> row"""
    out: dict[str, dict[float, dict[float, dict]]] = {}
    if not path.exists():
        return out
    with path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            ds = row["dataset"]
            eps = float(row["epsilon"])
            ms = float(row["minsup"])
            out.setdefault(ds, {}).setdefault(eps, {})[ms] = row
    return out


def _read_fig7_csv(path: Path) -> dict[str, dict[str, dict[float, dict]]]:
    """dataset -> x_fraction_key -> minsup -> row"""
    out: dict[str, dict[str, dict[float, dict]]] = {}
    if not path.exists():
        return out
    with path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            ds = row["dataset"]
            xf = row["x_fraction"]
            ms = float(row["minsup"])
            out.setdefault(ds, {}).setdefault(xf, {})[ms] = row
    return out


def plot_fig3(
    fig34: dict[str, dict[float, dict]], out_path: Path, datasets: tuple[str, ...]
) -> None:
    xs = _xs_positions()
    tick_labels = [str(v) for v in MINSUP_VALUES]
    series: list[tuple[dict, list[float]]] = []
    all_runtime: list[float] = []
    for name in datasets:
        sty = FIG34_LINE_STYLES[name]
        ys = []
        for ms in MINSUP_VALUES:
            row = fig34.get(name, {}).get(ms, {})
            ys.append(float(row.get("runtime_mean", 0.0)))
        all_runtime.extend(ys)
        series.append((sty, ys))

    fig, ax = plt.subplots(figsize=(10, 5.5))
    for zi, (sty, ys) in enumerate(series):
        ax.plot(
            xs,
            ys,
            color=sty["color"],
            marker=sty["marker"],
            linestyle=sty.get("linestyle", "-"),
            linewidth=2.6,
            markersize=9,
            markeredgecolor=_MARKER_EDGE,
            markeredgewidth=_MARKER_EDGewidth,
            label=sty["label"],
            zorder=10 + zi,
            clip_on=False,
        )
    ax.set_xticks(xs)
    ax.set_xticklabels(tick_labels)
    ax.set_xlabel(r"$minsup$", fontsize=12)
    ax.set_ylabel("Runtime(s)", fontsize=12)
    ax.set_title("Runtime analysis", fontsize=13, pad=14)
    _style_runtime_axes(ax, all_runtime)
    ax.grid(True, alpha=0.35, zorder=0)
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        borderaxespad=0.0,
        fontsize=9,
        framealpha=0.95,
        fancybox=True,
    )
    fig.subplots_adjust(right=0.74)
    fig.savefig(out_path, dpi=200, bbox_inches="tight", pad_inches=_SAVE_PAD_INCHES)
    plt.close(fig)


def plot_fig4(
    fig34: dict[str, dict[float, dict]], out_path: Path, datasets: tuple[str, ...]
) -> None:
    xs = _xs_positions()
    tick_labels = [str(v) for v in MINSUP_VALUES]
    fig, ax = plt.subplots(figsize=(10, 5.8))
    for zi, name in enumerate(datasets):
        sty = FIG34_LINE_STYLES[name]
        ys = []
        for ms in MINSUP_VALUES:
            row = fig34.get(name, {}).get(ms, {})
            ys.append(float(row.get("f1_mean", 0.0)))
        ax.plot(
            xs,
            ys,
            color=sty["color"],
            marker=sty["marker"],
            linestyle=sty.get("linestyle", "-"),
            linewidth=2.6,
            markersize=9,
            markeredgecolor=_MARKER_EDGE,
            markeredgewidth=_MARKER_EDGewidth,
            label=sty["label"],
            zorder=10 + zi,
            clip_on=False,
        )
    ax.set_xticks(xs)
    ax.set_xticklabels(tick_labels)
    ax.set_xlabel(r"$minsup$", fontsize=12)
    ax.set_ylabel("F1 score", fontsize=12)
    ax.set_title(r"Fig. 4: Performance of DP-FLMD in F1 score.", fontsize=12)
    _style_f1_axes(ax)
    ax.grid(True, alpha=0.35, zorder=0)
    ncol = min(3, max(1, len(datasets)))
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.28),
        ncol=ncol,
        fontsize=9,
        framealpha=0.95,
        fancybox=True,
    )
    fig.subplots_adjust(bottom=0.28)
    fig.savefig(out_path, dpi=200, bbox_inches="tight", pad_inches=_SAVE_PAD_INCHES)
    plt.close(fig)


def plot_fig5(
    fig5: dict[str, dict[float, dict[float, dict]]],
    out_path: Path,
    datasets: tuple[str, ...],
) -> None:
    xs = _xs_positions()
    tick_labels = [str(v) for v in MINSUP_VALUES]
    fig, axes = plt.subplots(2, 3, figsize=(14, 9), sharex=True, sharey=True)
    legend_ax = None
    for idx in range(6):
        r, c = divmod(idx, 3)
        ax = axes[r][c]
        if idx >= len(datasets):
            ax.axis("off")
            continue
        name = datasets[idx]
        for zi, xi in enumerate(FIG5_XI_VALUES):
            sty = FIG5_XI_STYLES[xi]
            ys = []
            for ms in MINSUP_VALUES:
                row = fig5.get(name, {}).get(xi, {}).get(ms, {})
                ys.append(float(row.get("f1_mean", 0.0)))
            ax.plot(
                xs,
                ys,
                color=sty["color"],
                marker=sty["marker"],
                linestyle=sty.get("linestyle", "-"),
                linewidth=2.2,
                markersize=7,
                markeredgecolor=_MARKER_EDGE,
                markeredgewidth=_MARKER_EDGewidth,
                label=sty["label"],
                zorder=10 + zi,
                clip_on=False,
            )
        ax.set_xticks(xs)
        ax.set_xticklabels(tick_labels, fontsize=8)
        _style_f1_axes(ax)
        ax.set_title(SUBPLOT_TITLES[name], fontsize=11)
        ax.grid(True, alpha=0.35, zorder=0)
        if c == 0:
            ax.set_ylabel("F1 score", fontsize=10)
        if r == 1:
            ax.set_xlabel(r"$minsup$", fontsize=10)
        legend_ax = ax
    handles, labels = (legend_ax or axes[0][0]).get_legend_handles_labels()
    fig.suptitle(r"Fig. 5: Performance of F1 score of DP-FLMD with different $\xi$.", fontsize=13, y=0.995)
    fig.tight_layout(rect=[0, 0.12, 1, 0.93])
    fig.legend(
        handles,
        labels,
        loc="lower center",
        ncol=3,
        fontsize=10,
        bbox_to_anchor=(0.5, -0.02),
        framealpha=0.95,
        fancybox=True,
    )
    fig.subplots_adjust(bottom=0.18)
    fig.savefig(out_path, dpi=200, bbox_inches="tight", pad_inches=_SAVE_PAD_INCHES)
    plt.close(fig)


def plot_fig6(
    fig6: dict[str, dict[float, dict[float, dict]]],
    out_path: Path,
    datasets: tuple[str, ...],
) -> None:
    xs = _xs_positions()
    tick_labels = [str(v) for v in MINSUP_VALUES]
    fig, axes = plt.subplots(2, 3, figsize=(14, 9), sharex=True, sharey=True)
    legend_ax = None
    for idx in range(6):
        r, c = divmod(idx, 3)
        ax = axes[r][c]
        if idx >= len(datasets):
            ax.axis("off")
            continue
        name = datasets[idx]
        for zi, eps in enumerate(FIG6_EPSILONS):
            sty = FIG6_EPS_STYLES[eps]
            ys = []
            for ms in MINSUP_VALUES:
                row = fig6.get(name, {}).get(eps, {}).get(ms, {})
                ys.append(float(row.get("f1_mean", 0.0)))
            ax.plot(
                xs,
                ys,
                color=sty["color"],
                marker=sty["marker"],
                linestyle=sty.get("linestyle", "-"),
                linewidth=2.2,
                markersize=7,
                markeredgecolor=_MARKER_EDGE,
                markeredgewidth=_MARKER_EDGewidth,
                label=sty["label"],
                zorder=10 + zi,
                clip_on=False,
            )
        ax.set_xticks(xs)
        ax.set_xticklabels(tick_labels, fontsize=8)
        _style_f1_axes(ax)
        ax.set_title(SUBPLOT_TITLES[name], fontsize=11)
        ax.grid(True, alpha=0.35, zorder=0)
        if c == 0:
            ax.set_ylabel("F1 score", fontsize=10)
        if r == 1:
            ax.set_xlabel(r"$minsup$", fontsize=10)
        legend_ax = ax
    handles, labels = (legend_ax or axes[0][0]).get_legend_handles_labels()
    fig.suptitle(r"Fig. 6: Performance of F1 score of DP-FLMD with different $\epsilon$.", fontsize=13, y=0.995)
    fig.tight_layout(rect=[0, 0.12, 1, 0.93])
    fig.legend(
        handles,
        labels,
        loc="lower center",
        ncol=4,
        fontsize=10,
        bbox_to_anchor=(0.5, -0.02),
        framealpha=0.95,
        fancybox=True,
    )
    fig.subplots_adjust(bottom=0.18)
    fig.savefig(out_path, dpi=200, bbox_inches="tight", pad_inches=_SAVE_PAD_INCHES)
    plt.close(fig)


def plot_fig7(
    fig7: dict[str, dict[str, dict[float, dict]]],
    out_path: Path,
    datasets: tuple[str, ...],
) -> None:
    xs = _xs_positions()
    tick_labels = [str(v) for v in MINSUP_VALUES]
    fig, axes = plt.subplots(2, 3, figsize=(14, 9), sharex=True, sharey=True)
    legend_ax = None
    for idx in range(6):
        r, c = divmod(idx, 3)
        ax = axes[r][c]
        if idx >= len(datasets):
            ax.axis("off")
            continue
        name = datasets[idx]
        for zi, (frac, sty) in enumerate(FIG7_X_STYLES):
            ys = []
            for ms in MINSUP_VALUES:
                row = fig7.get(name, {}).get(_x_fraction_key(frac), {}).get(ms, {})
                ys.append(float(row.get("f1_mean", 0.0)))
            ax.plot(
                xs,
                ys,
                color=sty["color"],
                marker=sty["marker"],
                linestyle=sty.get("linestyle", "-"),
                linewidth=2.2,
                markersize=7,
                markeredgecolor=_MARKER_EDGE,
                markeredgewidth=_MARKER_EDGewidth,
                label=sty["label"],
                zorder=10 + zi,
                clip_on=False,
            )
        ax.set_xticks(xs)
        ax.set_xticklabels(tick_labels, fontsize=8)
        _style_f1_axes(ax)
        ax.set_title(SUBPLOT_TITLES[name], fontsize=11)
        ax.grid(True, alpha=0.35, zorder=0)
        if c == 0:
            ax.set_ylabel("F1 score", fontsize=10)
        if r == 1:
            ax.set_xlabel(r"$minsup$", fontsize=10)
        legend_ax = ax
    handles, labels = (legend_ax or axes[0][0]).get_legend_handles_labels()
    fig.suptitle(r"Fig. 7: Performance of F1 score of DP-FLMD with different $x$.", fontsize=13, y=0.995)
    fig.tight_layout(rect=[0, 0.12, 1, 0.93])
    fig.legend(
        handles,
        labels,
        loc="lower center",
        ncol=4,
        fontsize=10,
        bbox_to_anchor=(0.5, -0.02),
        framealpha=0.95,
        fancybox=True,
    )
    fig.subplots_adjust(bottom=0.18)
    fig.savefig(out_path, dpi=200, bbox_inches="tight", pad_inches=_SAVE_PAD_INCHES)
    plt.close(fig)


def _plot_order(datasets: tuple[str, ...]) -> tuple[str, ...]:
    return tuple(d for d in PAPER_DATASET_ORDER if d in datasets)


def plot_all_figures_from_disk(out_dir: Path, datasets: tuple[str, ...]) -> None:
    """Render every figure from CSVs under ``out_dir`` (missing CSVs yield sparse plots)."""
    order = _plot_order(datasets)
    plot_fig3(_read_fig34_csv(out_dir / CSV_MINSUP_SWEEP), out_dir / FIG03_RUNTIME_VS_MINSUP, order)
    plot_fig4(_read_fig34_csv(out_dir / CSV_MINSUP_SWEEP), out_dir / FIG04_F1_VS_MINSUP, order)
    plot_fig5(_read_fig5_csv(out_dir / CSV_XI_SWEEP), out_dir / FIG05_F1_VS_MINSUP_XI, order)
    plot_fig6(_read_fig6_csv(out_dir / CSV_EPSILON_SWEEP), out_dir / FIG06_F1_VS_MINSUP_EPSILON, order)
    plot_fig7(_read_fig7_csv(out_dir / CSV_SAMPLE_FRACTION_SWEEP), out_dir / FIG07_F1_VS_MINSUP_SAMPLE, order)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_FIGURES_DIR,
        help=f"Directory for CSVs and PNGs (default: {DEFAULT_FIGURES_DIR})",
    )
    parser.add_argument(
        "--seeds",
        type=int,
        default=20,
        help="Random seeds per metric cell (default 20 for speed; use 100 to match the paper).",
    )
    parser.add_argument("--plot-only", action="store_true", help="Only plot from existing CSVs in output-dir.")
    parser.add_argument("--quick", action="store_true", help="seeds=5 for a fast dry run.")
    parser.add_argument(
        "--figure-sequence-cap",
        type=int,
        default=_FIGURE_SEQUENCE_CAP,
        help=f"Subsample datasets larger than this for figure sweeps only (0 = use full corpora). Default {_FIGURE_SEQUENCE_CAP}.",
    )
    parser.add_argument(
        "--datasets",
        type=str,
        default=",".join(PAPER_DATASET_ORDER),
        help="Comma-separated subset of: " + ",".join(PAPER_DATASET_ORDER),
    )
    args = parser.parse_args()
    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    n_seeds = 5 if args.quick else max(1, args.seeds)
    seeds = list(range(n_seeds))
    ds_list = tuple(s.strip() for s in args.datasets.split(",") if s.strip())
    for d in ds_list:
        if d not in DATASET_CONFIGS:
            raise SystemExit(f"Unknown dataset {d!r}. Choose from {list(DATASET_CONFIGS)}.")

    csv34 = out_dir / CSV_MINSUP_SWEEP
    csv5 = out_dir / CSV_XI_SWEEP
    csv6 = out_dir / CSV_EPSILON_SWEEP
    csv7 = out_dir / CSV_SAMPLE_FRACTION_SWEEP

    if args.plot_only:
        print("Plotting from existing CSVs...", flush=True)
        plot_all_figures_from_disk(out_dir, ds_list)
        print(f"Done. Figures and CSVs in: {out_dir}")
        return

    seq_cap: int | None = None if args.figure_sequence_cap <= 0 else args.figure_sequence_cap
    print("Loading datasets...", flush=True)
    data = _load_sequences(ds_list, sequence_cap=seq_cap)
    try:
        print(
            f"Collecting Fig.3–4 ({len(MINSUP_VALUES)} minsup × {len(ds_list)} datasets, seeds={n_seeds})...",
            flush=True,
        )
        rows34 = collect_fig3_fig4(data, seeds, ds_list)
        _write_csv(csv34, rows34)
        print("Plotting Fig. 3–4...", flush=True)
        order = _plot_order(ds_list)
        plot_fig3(_read_fig34_csv(csv34), out_dir / FIG03_RUNTIME_VS_MINSUP, order)
        plot_fig4(_read_fig34_csv(csv34), out_dir / FIG04_F1_VS_MINSUP, order)
        print(f"Wrote {FIG03_RUNTIME_VS_MINSUP}, {FIG04_F1_VS_MINSUP}", flush=True)

        print(f"Collecting Fig.5 (ξ sweep, seeds={n_seeds})...", flush=True)
        rows5 = collect_fig5(data, seeds, ds_list)
        _write_csv(csv5, rows5)
        print("Plotting Fig. 5...", flush=True)
        plot_fig5(_read_fig5_csv(csv5), out_dir / FIG05_F1_VS_MINSUP_XI, order)
        print(f"Wrote {FIG05_F1_VS_MINSUP_XI}", flush=True)

        print(f"Collecting Fig.6 (ε sweep, seeds={n_seeds})...", flush=True)
        rows6 = collect_fig6(data, seeds, ds_list)
        _write_csv(csv6, rows6)
        print("Plotting Fig. 6...", flush=True)
        plot_fig6(_read_fig6_csv(csv6), out_dir / FIG06_F1_VS_MINSUP_EPSILON, order)
        print(f"Wrote {FIG06_F1_VS_MINSUP_EPSILON}", flush=True)

        print(f"Collecting Fig.7 (x sweep, seeds={n_seeds})...", flush=True)
        rows7 = collect_fig7(data, seeds, ds_list)
        _write_csv(csv7, rows7)
        print("Plotting Fig. 7...", flush=True)
        plot_fig7(_read_fig7_csv(csv7), out_dir / FIG07_F1_VS_MINSUP_SAMPLE, order)
        print(f"Wrote {FIG07_F1_VS_MINSUP_SAMPLE}", flush=True)
    except KeyboardInterrupt:
        print("\nInterrupted — refreshing plots from CSVs on disk...", flush=True)
        plot_all_figures_from_disk(out_dir, ds_list)
        raise SystemExit(130) from None

    print(f"Done. Figures and CSVs in: {out_dir}")


if __name__ == "__main__":
    main()
