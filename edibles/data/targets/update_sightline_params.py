"""Merge literature sightline parameters into parameters.csv and choose preferred values.

Input:  sightline_literature.csv  (made by build_sightline_literature.py)
        sightline_references.csv
Output: parameters.csv and references.csv, updated in place.

For the parameters handled here (logNHI, logNH2, fH2, RV, Fstar) all existing rows
in parameters.csv are replaced by the literature rows, then one preferred value
per target is chosen by the source order below (agreed for the DR5 paper,
2026-11-28). Measured values are preferred over limits; a limit is used only when
a target has nothing else.

f(H2) = 2 N(H2) / [N(HI) + 2 N(H2)] is then COMPUTED from the preferred N(HI) and
N(H2) and stored as the preferred fH2 (reference EDIBLES_fH2_computed, the two
input references in `note`). Published fH2 values stay in the file as alternatives.

Other parameters (SpType, EBV, ...) are not touched.

Usage:  python update_sightline_params.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PARAMS = ["logNHI", "logNH2", "fH2", "RV", "Fstar"]

FUSE = ["2021ApJ...911...55S", "2009ApJS..180..125R", "2002ApJ...577..221R"]
ORDER = {
    # direct Lyman-alpha measurements first, compilations last
    "logNHI": ["1994ApJS...93..211D", "2009ApJ...700.1299J", *FUSE,
               "1978ApJ...224..132B", "1977ApJ...216..291S", "2012ApJS..199....8G"],
    # FUSE first, then Copernicus, then compilations
    "logNH2": [*FUSE, "1977ApJ...216..291S", "1978ApJ...224..132B",
               "2009ApJ...700.1299J", "2012ApJS..199....8G"],
    # full extinction-curve fits first, then Dark Dust (EDIBLES targets), then Wegner
    "RV": ["2007ApJ...663..320F", "2019ApJ...886..108F", "2004ApJ...616..912V",
           "2009ApJ...705.1320G", "2023A&A...676A.132S", "2020A&A...641A..35S",
           "2003AN....324..219W"],
    "Fstar": ["2009ApJ...700.1299J"],
}


def is_limit(note):
    return isinstance(note, str) and "limit" in note.lower()


def is_component(note):
    return isinstance(note, str) and "component only" in note.lower()


def quality(note):
    """0 = whole-sightline measurement, 1 = single velocity component, 2 = limit."""
    return 2 if is_limit(note) else 1 if is_component(note) else 0


def choose(rows, order):
    """Index of the preferred row: best quality first, then first source in `order`."""
    for q in (0, 1, 2):
        for ref in order:
            hit = rows[(rows["reference"] == ref) & (rows["note"].map(quality) == q)]
            if len(hit):
                return hit.index[0], ref, q == 2
    return None, None, None


def main():
    p = pd.read_csv(HERE / "parameters.csv", keep_default_na=False)
    lit = pd.read_csv(HERE / "sightline_literature.csv", keep_default_na=False)
    lit = lit[lit["parameter"].isin(PARAMS)].copy()
    lit["preferred"] = 0

    unknown = set(lit["reference"]) - {r for o in ORDER.values() for r in o}
    if unknown:
        print("NOTE: references without a place in the source order (never preferred):",
              ", ".join(sorted(unknown)))

    p = pd.concat([p[~p["parameter"].isin(PARAMS)], lit], ignore_index=True)

    # --- preferred values by source order
    chosen = {}
    for par, order in ORDER.items():
        for target, rows in p[p["parameter"] == par].groupby("target"):
            idx, ref, limit = choose(rows, order)
            if idx is not None:
                p.loc[idx, "preferred"] = 1
                chosen[(target, par)] = p.loc[idx]

    # --- computed f(H2) from the preferred column densities
    new = []
    for target in sorted({t for t, _ in chosen}):
        hi, h2 = chosen.get((target, "logNHI")), chosen.get((target, "logNH2"))
        if hi is None or h2 is None:
            continue
        n1, n2 = 10 ** float(hi["value"]), 10 ** float(h2["value"])
        f = 2 * n2 / (n1 + 2 * n2)
        # propagate symmetric dex errors (mean of lo/hi) -- approximate
        def dex(r):
            e = [float(x) for x in (r["err_lo"], r["err_hi"]) if str(x) not in ("", "nan")]
            return np.mean(e) if e else np.nan
        s1, s2 = dex(hi) * np.log(10) * n1, dex(h2) * np.log(10) * n2
        df_dn1, df_dn2 = -2 * n2 / (n1 + 2 * n2) ** 2, 2 * n1 / (n1 + 2 * n2) ** 2
        err = np.hypot(df_dn1 * s1, df_dn2 * s2)
        # f rises with N(H2) and falls with N(HI): an upper limit on N(H2) or a lower
        # limit on N(HI) makes f an upper limit, and vice versa.
        def kind(r):
            n = str(r["note"]).lower()
            return "upper" if "upper limit" in n else "lower" if "lower limit" in n else None
        k1, k2 = kind(hi), kind(h2)
        f_up = (k2 == "upper") or (k1 == "lower")
        f_lo = (k2 == "lower") or (k1 == "upper")
        limits = [n for n, k in (("N(HI)", k1), ("N(H2)", k2)) if k]
        note = f"computed from N(HI) [{hi['reference']}] and N(H2) [{h2['reference']}]"
        if f_up and f_lo:
            note += "; unconstrained, since both column densities are limits"
        elif f_up or f_lo:
            note += (f"; {'upper' if f_up else 'lower'} limit, since "
                     + " and ".join(limits) + " is a limit")
        e = "" if np.isnan(err) or limits else f"{err:.3f}"
        new.append(dict(target=target, parameter="fH2", value=f"{f:.3f}", err_lo=e,
                        err_hi=e, reference="EDIBLES_fH2_computed", preferred=1, note=note))
    p.loc[p["parameter"] == "fH2", "preferred"] = 0
    p = pd.concat([p, pd.DataFrame(new)], ignore_index=True)

    # --- tidy order: same parameter/target order as before, preferred first
    order = {t: i for i, t in enumerate(pd.read_csv(HERE / "targets.csv")["target"])}
    p["_t"] = p["target"].map(order)
    p = p.sort_values(["parameter", "_t", "preferred"], ascending=[True, True, False],
                      kind="stable").drop(columns="_t")
    p.to_csv(HERE / "parameters.csv", index=False)

    # --- references
    refs = pd.read_csv(HERE / "references.csv", keep_default_na=False)
    lref = pd.read_csv(HERE / "sightline_references.csv", keep_default_na=False)
    local = pd.DataFrame([dict(reference="EDIBLES_fH2_computed", bibcode="",
                               short="computed here from the preferred N(HI) and N(H2)",
                               note="f(H2) = 2N(H2)/[N(HI)+2N(H2)]")])
    refs = pd.concat([refs, lref, local]).drop_duplicates("reference", keep="first")
    refs.sort_values("reference").to_csv(HERE / "references.csv", index=False)

    pref = p[p["preferred"].astype(str) == "1"]
    print(pref[pref["parameter"].isin(PARAMS)].groupby("parameter")["target"].nunique()
          .rename("targets with preferred value").to_string())


if __name__ == "__main__":
    main()
