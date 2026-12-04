"""Figures for The EDIBLES Handbook, made from edibles/data/targets.

Usage:
    python make_handbook_figures.py [--handbook HANDBOOK_DIR]

Writes <HANDBOOK_DIR>/figures/sptype_histogram.pdf (default: current directory).
"""

import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

TARGETS_DIR = Path(__file__).resolve().parents[2] / "data" / "targets"

# Luminosity-class groups, in stacking order (bottom to top).
LUM_GROUPS = ["V", "IV", "III", "II", "I", "not given"]
LUM_LABELS = {
    "V": "V",
    "IV": "IV",
    "III": "III",
    "II": "II",
    "I": "I (Ia, Iab, Ib)",
    "not given": "not given",
}
LUM_COLOURS = {
    "V": "#1f77b4",
    "IV": "#6baed6",
    "III": "#2ca02c",
    "II": "#ff7f0e",
    "I": "#d62728",
    "not given": "#bbbbbb",
}

# Bins: every integer subtype from O3 to B9, then the stars outside O3-B9.
OB_BINS = [f"O{i}" for i in range(3, 10)] + [f"B{i}" for i in range(10)]
OTHER_BINS = ["WR", "A", "F/G"]


def classify(sptype):
    """Return (bin, luminosity group) for a preferred spectral type.

    Composite types are binned by the first component listed; half and decimal
    subtypes go into the integer subtype below (O9.7 -> O9, B2.5 -> B2).
    """
    s = sptype.strip()
    if s.startswith("W"):
        return "WR", None
    if s[0] in "FG":
        return "F/G", "not given"
    m = re.match(r"^([OBA])[CN]?(\d+)(\.\d+)?", s)
    if not m:
        raise ValueError(f"cannot parse spectral type {sptype!r}")
    sbin = "A" if m.group(1) == "A" else f"{m.group(1)}{m.group(2)}"
    rest = s[m.end():]
    lm = re.search(r"(III|II|IV|I|V)", rest)
    lum = lm.group(1) if lm else "not given"
    return sbin, lum


def sptype_histogram(outfile):
    par = pd.read_csv(TARGETS_DIR / "parameters.csv", dtype=str)
    sp = par[(par.parameter == "SpType") & (par.preferred == "1")]
    cls = sp.value.apply(classify)
    df = pd.DataFrame({"bin": [c[0] for c in cls], "lum": [c[1] for c in cls]})

    bins = OB_BINS + OTHER_BINS
    x = np.arange(len(bins), dtype=float)
    x[len(OB_BINS):] += 0.8  # gap before the non-OB stars

    fig, ax = plt.subplots(figsize=(8, 3.6))
    bottom = np.zeros(len(bins))
    for lum in LUM_GROUPS:
        n = np.array([((df.bin == b) & (df.lum == lum)).sum() for b in bins])
        if n.sum():
            ax.bar(x, n, bottom=bottom, width=0.8, color=LUM_COLOURS[lum],
                   label=LUM_LABELS[lum], edgecolor="white", linewidth=0.5)
            bottom += n
    # Wolf-Rayet systems have no MK luminosity class.
    nwr = (df.bin == "WR").sum()
    ax.bar(x[bins.index("WR")], nwr, width=0.8, color="#7f3f98",
           label="Wolf–Rayet", edgecolor="white", linewidth=0.5)
    bottom[bins.index("WR")] += nwr

    for xi, n in zip(x, bottom):
        if n:
            ax.text(xi, n + 0.3, f"{int(n)}", ha="center", va="bottom", fontsize=8)

    ax.set_xticks(x)
    ax.set_xticklabels(bins)
    ax.set_xlim(x[0] - 0.7, x[-1] + 0.7)
    ax.set_ylim(0, bottom.max() * 1.15)
    ax.set_xlabel("Spectral type (first component; subtypes rounded down)")
    ax.set_ylabel("Number of targets")
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.legend(title="Luminosity class", fontsize=8, title_fontsize=8,
              frameon=False, loc="upper right")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()

    assert int(bottom.sum()) == len(sp), "every target must be in a bin"
    outfile.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(outfile)
    print(f"{outfile}: {len(sp)} targets")
    return df


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--handbook", type=Path, default=Path("."),
                    help="handbook folder; the figure goes into its figures/")
    args = ap.parse_args()
    sptype_histogram(args.handbook / "figures" / "sptype_histogram.pdf")


if __name__ == "__main__":
    main()
