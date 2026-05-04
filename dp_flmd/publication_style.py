"""Publication defaults (Table I) and matplotlib styling for DP-FLMD figures."""

from __future__ import annotations

# X-axis for Figs. 3, 4, 6, 7
MINSUP_VALUES: list[float] = [0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7]

# Table I defaults (paper)
TABLE_I_EPSILON: float = 3.0
TABLE_I_XI: float = 0.01
TABLE_I_DELTA: int = 1
TABLE_I_TOP_MOTIFS_N: int = 30

# Subplot order (a)–(e); sixth cell in 2×3 grid left blank
PAPER_DATASET_ORDER: tuple[str, ...] = (
    "promoters",
    "chr_un",
    "splice",
    "chr_y",
    "centers",
)

# l_max per Table I
PAPER_L_MAX: dict[str, int] = {
    "promoters": 4,
    "chr_un": 4,
    "splice": 5,
    "chr_y": 4,
    "centers": 5,
}

# Fig. 5 — filtering error threshold ξ
FIG5_XI_VALUES: tuple[float, ...] = (0.1, 0.01, 0.001)
FIG5_XI_STYLES: dict[float, dict] = {
    0.1: {
        "color": "#2ca02c",
        "marker": "s",
        "linestyle": "-",
        "label": r"$\xi=0.1$",
    },
    0.01: {
        "color": "#1f77b4",
        "marker": "o",
        "linestyle": "--",
        "label": r"$\xi=0.01$",
    },
    0.001: {
        "color": "#d62728",
        "marker": "D",
        "linestyle": "-.",
        "label": r"$\xi=0.001$",
    },
}

# Fig. 6
FIG6_EPSILONS: tuple[float, ...] = (2.0, 3.0, 5.0, 10.0)

# Fig. 7 — x as fraction of |D| (stable keys for CSV round-trip)
FIG7_X_FRACTIONS: tuple[float, ...] = (1.0, round(2.0 / 3.0, 12), 0.5, 0.1)

# Figs. 3–4: distinct linestyle + marker so overlapping curves stay readable
FIG34_LINE_STYLES: dict[str, dict] = {
    "promoters": {"color": "#d62728", "marker": "D", "linestyle": "-", "label": "Promoters"},
    "chr_un": {"color": "#1f77b4", "marker": "*", "linestyle": "--", "label": "ChrUn"},
    "splice": {"color": "#006400", "marker": "o", "linestyle": "-.", "label": "Splice"},
    "chr_y": {"color": "#17becf", "marker": "h", "linestyle": (0, (3, 1, 1, 1)), "label": "ChrY"},
    "centers": {"color": "#9467bd", "marker": "p", "linestyle": (0, (5, 2)), "label": "Centers"},
}

# Fig. 6 — different linestyles so ε curves do not visually merge
FIG6_EPS_STYLES: dict[float, dict] = {
    2.0: {"color": "#006400", "marker": "o", "linestyle": "-", "label": r"$\epsilon=2$"},
    3.0: {"color": "#1f77b4", "marker": "s", "linestyle": "--", "label": r"$\epsilon=3$"},
    5.0: {"color": "#fdae61", "marker": "d", "linestyle": "-.", "label": r"$\epsilon=5$"},
    10.0: {"color": "#a50f15", "marker": "x", "linestyle": (0, (5, 2)), "label": r"$\epsilon=10$"},
}

# Fig. 7
FIG7_X_STYLES: list[tuple[float, dict]] = [
    (1.0, {"color": "#d62728", "marker": "X", "linestyle": "-", "label": r"$x=|D|$"}),
    (round(2.0 / 3.0, 12), {"color": "#ff7f0e", "marker": "D", "linestyle": "--", "label": r"$x=2|D|/3$"}),
    (0.5, {"color": "#7ec8e3", "marker": "s", "linestyle": "-.", "label": r"$x=|D|/2$"}),
    (0.1, {"color": "#006400", "marker": "o", "linestyle": (0, (5, 2)), "label": r"$x=|D|/10$"}),
]

SUBPLOT_TITLES: dict[str, str] = {
    "promoters": "(a) Promoters",
    "chr_un": "(b) ChrUn",
    "splice": "(c) Splice",
    "chr_y": "(d) ChrY",
    "centers": "(e) Centers",
}
