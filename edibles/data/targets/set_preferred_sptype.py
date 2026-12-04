"""Choose the preferred spectral type for every target in parameters.csv.

The preferred type is taken from the first source in this order that has a
classification for the star (agreed for the DR5 paper, 2026-11-28):

  1. GOSSS (Sota et al. 2011, 2014; Maiz Apellaniz et al. 2016)
  2. IACOB (Negueruela et al. 2024; Burssens et al. 2020)
  3. Dark Dust papers (Siebenmorgen et al. 2020, 2023; classified from EDIBLES spectra)
  4. Classic OB classification papers (Walborn 1972; Conti & Alschuler 1971;
     Garrison et al. 1977; Hiltner et al. 1969)
  5. The paper SIMBAD adopts its type from, unless that is Houk or the HD catalogue
  6. Houk's Michigan catalogues (vols 1-5)
  7. The 2020 EDIBLES target spreadsheet (last resort)

Stars with composite or peculiar spectra are chosen by hand in HAND_CHOICES.
Only the `preferred` flag and `note` of SpType rows are changed; all other rows
of parameters.csv are left as they are.

Usage:  python set_preferred_sptype.py
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent

TIERS = [
    ("GOSSS", ["2016ApJS..224....4M", "2014ApJS..211...10S", "2011ApJS..193...24S"]),
    ("IACOB", ["2024A&A...690A.176N", "2020A&A...639A..81B"]),
    ("Dark Dust", ["2023A&A...676A.132S", "2020A&A...641A..35S"]),
    ("classic OB", ["1972AJ.....77..312W", "1971ApJ...170..325C", "1977ApJS...35..111G",
                    "1969ApJ...157..313H"]),
]
HOUK = ["1999MSS...C05....0H", "1988MSS...C04....0H", "1982MSS...C03....0H",
        "1978MSS...C02....0H", "1975MSS...C01....0H"]
NOT_FROM_SIMBAD = set(HOUK) | {"1993yCat.3135....0C"}   # use these only via their own tier
SPREADSHEET = ["EDIBLES_targets2020_EDIBLES", "EDIBLES_targets2020_MK"]

# target: (value, reference, reason)
HAND_CHOICES = {
    "HD68273": ("WC8+O7.5III-V", "1999A&A...345..163D", "gam Vel, WR binary"),
    "HD113904": ("WC6(+O9.5/B0Iab)", "1981SSRv...28..227V", "tet Mus, WR binary (van der Hucht catalogue)"),
    "HD101065": ("F8/G0p", "1961Nat...189..739P", "Przybylski's star, roAp"),
    "HD157978": ("A1IVs+A2Vs+G0III", "1995ApJS...99..135A", "composite spectrum"),
    "HD144217": ("B0.5V", "1968ApJS...17..371L",
                 "bet01 Sco; SIMBAD's adopted source is not in its measurement list"),
    # After a visual comparison of the 437 nm spectra with classification standards
    # (projects/dr5_paper/plot_sptype_spectra.py, 2026-12-04): the rule-based type
    # clearly disagrees with the spectrum. (HD 114886 and HD 124314 now get their
    # GOSSS type and HD 36695 SIMBAD's adopted type by the rules, after the missing
    # rows were added to parameters.csv.)
    "HD61827": ("B3Iab:", "1976AJ.....81..225M",
                "no He II, Si II and Mg II present: mid-B supergiant, not O8/9 (Houk)"),
    "HD185859": ("B0.5Ia", "1968ApJS...17..371L",
                 "Si IV and strong Si III/O II: B0.5 Ia, not B3 (Dark Dust)"),
    "HD179406": ("B3V", "1968ApJS...17..371L",
                 "20 Aql: dwarf spectrum, not class II (Houk)"),
    "HD161056": ("B1.5V", "1968ApJS...17..371L",
                 "broad lines, strong He I: early-B dwarf, not B3 II/III (Houk)"),
    "HD40111": ("B1Ib", "1968ApJS...17..371L",
                "139 Tau: metal lines weaker than the B1 Ia standard (Dark Dust gives Ia)"),
    "HD171957": ("B9IV", "1969AJ.....74..375C",
                 "broad Balmer wings: not class II/III (Houk)"),
}


def choose(rows, simbad_bib):
    """Return (index, note) of the preferred row for one target."""
    by_ref = {r: i for i, r in zip(rows.index, rows["reference"])}
    for name, bibs in TIERS:
        for b in bibs:
            if b in by_ref:
                return by_ref[b], f"preferred: {name} (rule)"
    if simbad_bib and simbad_bib not in NOT_FROM_SIMBAD and simbad_bib in by_ref:
        return by_ref[simbad_bib], "preferred: source adopted by SIMBAD (rule)"
    for b in HOUK:
        if b in by_ref:
            return by_ref[b], "preferred: Houk (rule)"
    for b in SPREADSHEET:
        if b in by_ref and rows.loc[by_ref[b], "value"].strip("- "):
            return by_ref[b], "preferred: 2020 spreadsheet, no better source (rule)"
    return None, ""


def main():
    path = HERE / "parameters.csv"
    p = pd.read_csv(path, keep_default_na=False)
    sp = p["parameter"] == "SpType"
    p.loc[sp, "preferred"] = 0
    p.loc[sp & p["note"].str.startswith(("preferred:", "provisional")), "note"] = ""

    summary = {}
    for target, rows in p[sp].groupby("target"):
        adopted = rows[rows["reference"] == "SIMBAD_adopted"]
        simbad_bib = adopted["note"].iloc[0].replace("SIMBAD cites ", "") if len(adopted) else ""
        if target in HAND_CHOICES:
            value, ref, why = HAND_CHOICES[target]
            hit = rows[(rows["value"] == value) & (rows["reference"] == ref)]
            if hit.empty:
                raise SystemExit(f"hand choice for {target} not found in parameters.csv")
            idx, note = hit.index[0], f"preferred: hand choice ({why})"
        else:
            idx, note = choose(rows, simbad_bib)
        if idx is None:
            summary.setdefault("none", []).append(target)
            continue
        p.loc[idx, "preferred"] = 1
        p.loc[idx, "note"] = note
        summary.setdefault(note.split(" (")[0].replace("preferred: ", ""), []).append(target)

    p.to_csv(path, index=False)
    for k, v in summary.items():
        print(f"{len(v):4d}  {k}" + (f": {', '.join(v)}" if k in ("none", "hand choice") else ""))


if __name__ == "__main__":
    main()
