"""Generate the LaTeX tables for the EDIBLES DR5 paper.

Reads the target information in edibles/data/targets/ and writes:

    <overleaf>/tables/targets.tex       one row per target (longtable)
    <overleaf>/tables/observations.tex  observing log, one row per observation (longtable)

Both are longtables, so they must sit in a one-column part of the paper (e.g. an
appendix after \\onecolumn) and main.tex needs \\usepackage{longtable}.

Values shown for spectral type and E(B-V) are the rows flagged preferred = 1 in
parameters.csv. References are numbered in the table notes; bibcode references
are cited with \\citet{bibcode}, so they need a matching entry in the paper's
bibliography.bib (the script lists the ones that are missing).

Usage:  python make_paper_tables.py [--out OVERLEAF_DIR]
"""
import argparse
import re
from pathlib import Path

import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

DATA = Path(__file__).resolve().parents[2] / "data" / "targets"
OVERLEAF = Path("/Dropbox/Apps/ShareLaTeX/EDIBLES DR5")

GREEK = {"alf": "alpha", "bet": "beta", "gam": "gamma", "del": "delta", "eps": "epsilon",
         "zet": "zeta", "eta": "eta", "tet": "theta", "iot": "iota", "kap": "kappa",
         "lam": "lambda", "mu.": "mu", "nu.": "nu", "ksi": "xi", "omi": "omicron",
         "pi.": "pi", "rho": "rho", "sig": "sigma", "tau": "tau", "ups": "upsilon",
         "phi": "phi", "chi": "chi", "psi": "psi", "ome": "omega"}


def star_name(alt_names):
    """Pick a Bayer (preferred) or Flamsteed designation and render it in LaTeX."""
    if not isinstance(alt_names, str):
        return ""
    names = [n.strip() for n in alt_names.split(";")]
    for n in names:                                    # Bayer: 'zet Per', 'del01 Ori'
        m = re.match(r"^([a-z]{2}[a-z.])(\d*)\s+([A-Z][a-z]{2})$", n)
        if m and m.group(1) in GREEK:
            g = GREEK[m.group(1)]
            g = "o" if g == "omicron" else f"\\{g}"
            sup = f"^{{{int(m.group(2))}}}" if m.group(2) else ""
            return f"${g}{sup}$~{m.group(3)}"
    for n in names:                                    # Flamsteed: '13 Tau'
        if re.match(r"^\d+\s+[A-Z][a-z]{2}$", n):
            return n.replace(" ", "~")
    return ""


def tex(s):
    return str(s).replace("&", r"\&").replace("_", r"\_").replace("%", r"\%")


class RefNumbers:
    """Number references in order of first use; render the table-note list."""
    def __init__(self, refs):
        self.refs = refs.set_index("reference")
        self.order = []

    def __call__(self, key):
        if key not in self.order:
            self.order.append(key)
        return str(self.order.index(key) + 1)

    def note(self):
        items = []
        for i, key in enumerate(self.order, 1):
            r = self.refs.loc[key]
            if isinstance(r["bibcode"], str) and r["bibcode"]:
                items.append(f"({i}) \\citet{{{r['bibcode']}}}")
            else:
                items.append(f"({i}) {tex(r['short'])}")
        return "; ".join(items) + "."

    def bibcodes(self):
        return [self.refs.loc[k, "bibcode"] for k in self.order
                if isinstance(self.refs.loc[k, "bibcode"], str) and self.refs.loc[k, "bibcode"]]


def preferred(params, parameter):
    p = params[(params["parameter"] == parameter) & (params["preferred"] == 1)]
    return p.set_index("target")


def targets_table(targets, params, obs, refs):
    sptype, ebv = preferred(params, "SpType"), preferred(params, "EBV")
    c = SkyCoord(targets["ra_deg"].values * u.deg, targets["dec_deg"].values * u.deg)
    ra = c.ra.to_string(unit=u.hour, sep=":", precision=2, pad=True)
    dec = c.dec.to_string(sep=":", precision=1, alwayssign=True, pad=True)
    per_target = obs.groupby("target").agg(
        nights=("night", "nunique"),
        runs=("prog_id", lambda s: ",".join(sorted({re.search(r"\((\w)\)", x).group(1)
                                                    for x in s}))))
    lines = []
    for (_, t), r, d in zip(targets.iterrows(), ra, dec):
        st = sptype.loc[t.target] if t.target in sptype.index else None
        eb = ebv.loc[t.target] if t.target in ebv.index else None
        o = per_target.loc[t.target]
        lines.append(" & ".join([
            t.hd.replace(" ", "~"), star_name(t.alt_names), r, d.replace("-", "$-$", 1),
            tex(st.value) if st is not None else "\\ldots",
            refs(st.reference) if st is not None else "",
            f"{t.V:.2f}",
            f"{float(eb.value):.2f}" if eb is not None else "\\ldots",
            refs(eb.reference) if eb is not None else "",
            str(o.nights), o.runs]) + r" \\")
    head = (r"HD & Name & RA (J2000) & Dec (J2000) & Sp.\ type & Ref. & $V$ & "
            r"$E(B-V)$ & Ref. & $N_\mathrm{nights}$ & Run \\")
    return longtable("lllllrrrrrl", head, lines,
                     caption="EDIBLES targets: coordinates, spectral types, $V$ magnitudes "
                             "and colour excesses, with the number of nights each target was "
                             "observed and the ESO sub-run(s) of programme 194.C-0833.",
                     label="tab:targets",
                     note="Coordinates and $V$ from SIMBAD. References: " + refs.note())


def fmt_value(row, digits):
    """'value', 'value +/- err', or '<value' for a parameters.csv row."""
    if row is None:
        return r"\ldots"
    v = f"{float(row['value']):.{digits}f}"
    note = row["note"] if isinstance(row["note"], str) else ""
    if "unconstrained" in note.lower():
        return r"\ldots"
    if "upper limit" in note.lower():
        return f"$<${v}"
    if "lower limit" in note.lower():
        return f"$>${v}"
    errs = [float(e) for e in (row["err_lo"], row["err_hi"]) if pd.notna(e) and e != ""]
    if not errs:
        return v
    if len(errs) == 2 and abs(errs[0] - errs[1]) > 0.5 * 10 ** -digits:
        return f"${v}^{{+{errs[1]:.{digits}f}}}_{{-{errs[0]:.{digits}f}}}$"
    return f"${v}\\pm{max(errs):.{digits}f}$"


# (parameter, header, decimals, show reference column)
# E(B-V) is in the targets table; F* is always Jenkins (2009), cited in the caption.
SIGHTLINE_COLS = [("RV", r"$R_V$", 2, True),
                  ("logNHI", r"$\log N(\mathrm{H\,I})$", 2, True),
                  ("logNH2", r"$\log N(\mathrm{H_2})$", 2, True),
                  ("fH2", r"$f(\mathrm{H_2})$", 2, True), ("Fstar", r"$F_*$", 2, False)]


def sightline_table(targets, params, refs):
    pref = {par: preferred(params, par) for par, _, _, _ in SIGHTLINE_COLS}
    lines = []
    for _, t in targets.iterrows():
        cells = [t.hd.replace(" ", "~"), star_name(t.alt_names)]
        for par, _, digits, with_ref in SIGHTLINE_COLS:
            row = pref[par].loc[t.target] if t.target in pref[par].index else None
            if isinstance(row, pd.DataFrame):          # should not happen: one preferred row
                row = row.iloc[0]
            if par == "fH2" and row is not None and float(row["value"]) < 0.005:
                cell = "$<$0.01"            # tiny fractions, including those from N(H2) limits
            else:
                cell = fmt_value(row, digits)
            cells.append(cell)
            if with_ref:
                cells.append(refs(row["reference"]) if row is not None else "")
        lines.append(" & ".join(cells) + r" \\")
    head = "HD & Name & " + " & ".join(f"{h} & Ref." if r else h
                                       for _, h, _, r in SIGHTLINE_COLS) + r" \\"
    cols = "ll" + "".join("rr" if r else "r" for *_, r in SIGHTLINE_COLS)
    return longtable(cols, head, lines,
                     caption="Line-of-sight properties of the EDIBLES targets: "
                             "total-to-selective extinction $R_V$, H\\,{\\sc i} and H$_2$ column "
                             "densities (cm$^{-2}$), molecular fraction "
                             "$f(\\mathrm{H_2}) = 2N(\\mathrm{H_2})/[N(\\mathrm{H\\,I}) + "
                             "2N(\\mathrm{H_2})]$ and the depletion strength $F_*$ of "
                             "\\citet{2009ApJ...700.1299J}.",
                     label="tab:sightlines",
                     note="References: " + refs.note())


def observations_table(targets, obs):
    order = {t: i for i, t in enumerate(targets["target"])}
    hd = targets.set_index("target")["hd"]
    obs = obs.sort_values(["target", "tpl_start"], key=lambda s: s.map(order)
                          if s.name == "target" else s)
    dr5 = {"yes": "yes", "no": "no", "partial": "partial"}
    lines = [" & ".join([
        hd[o.target].replace(" ", "~"), o.tpl_start.replace("T", " "),
        re.search(r"\((\w)\)", o.prog_id).group(1), o.settings,
        f"{o.n_exp_blue}/{o.n_exp_red}", dr5[o.in_dr5]]) + r" \\"
        for _, o in obs.iterrows()]
    head = (r"HD & Template start (UT) & Run & Setting (nm) & "
            r"$N_\mathrm{exp}$ (blue/red) & In DR5 \\")
    return longtable("llllll", head, lines,
                     caption="Observing log of ESO programme 194.C-0833. Each row is one "
                             "execution of an observing template, which exposes the blue and "
                             "red arm of UVES simultaneously in one of two dichroic settings.",
                     label="tab:obslog",
                     note="`partial': only one of the two arms is included in DR5.")


def longtable(cols, head, lines, caption, label, note):

    return "\n".join([
        "% Generated by edibles/projects/dr5_paper/make_paper_tables.py -- do not edit by hand.",
        r"\begin{small}",
        rf"\begin{{longtable}}{{{cols}}}",
        rf"\caption{{{caption}}}\label{{{label}}}\\",
        r"\hline\hline", head, r"\hline", r"\endfirsthead",
        rf"\caption{{continued.}}\\", r"\hline\hline", head, r"\hline", r"\endhead",
        r"\hline", r"\endfoot",
        r"\hline", r"\endlastfoot",
        *lines,
        r"\end{longtable}",
        r"\end{small}",
        # The note goes below the table, not inside it: bibcode citation keys
        # such as 2020A&A...641A..35S contain '&', which breaks table cells.
        rf"\noindent{{\footnotesize \textbf{{Notes to Table~\ref{{{label}}}.}} {note}\par}}",
        r"\bigskip", ""])


def missing_from_bib(bibcodes, bibfile):
    if not bibfile.exists():
        return bibcodes
    keys = set(re.findall(r"@\w+\s*\{\s*([^,\s]+)\s*,", bibfile.read_text(errors="ignore")))
    return [b for b in bibcodes if b not in keys]


def build_all(targets, params, refs, obs):
    """Return ({filename: tex}, [cited bibcodes]) for all paper tables."""
    t_refs, s_refs = RefNumbers(refs), RefNumbers(refs)   # each table numbers its own refs
    files = {"targets.tex": targets_table(targets, params, obs, t_refs),
             "sightlines.tex": sightline_table(targets, params, s_refs),
             "observations.tex": observations_table(targets, obs)}
    cited = list(dict.fromkeys(t_refs.bibcodes() + s_refs.bibcodes()
                               + ["2009ApJ...700.1299J"]))   # also cited in a caption
    return files, cited


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=OVERLEAF, help="Overleaf project folder")
    args = ap.parse_args()

    targets = pd.read_csv(DATA / "targets.csv")
    params = pd.read_csv(DATA / "parameters.csv")
    refs = pd.read_csv(DATA / "references.csv", keep_default_na=False)
    obs = pd.read_csv(DATA / "observations.csv")

    outdir = args.out / "tables"
    outdir.mkdir(exist_ok=True)
    tex_files, cited = build_all(targets, params, refs, obs)
    for name, text in tex_files.items():
        (outdir / name).write_text(text)
    print("wrote", ", ".join(str(outdir / n) for n in tex_files))

    missing = missing_from_bib(cited, args.out / "bibliography.bib")
    if missing:
        print("cited but not in bibliography.bib:", ", ".join(missing))


if __name__ == "__main__":
    main()
