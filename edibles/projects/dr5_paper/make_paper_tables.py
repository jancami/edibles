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

With --handbook HANDBOOK_DIR it also writes handbook versions of the three tables to
<handbook>/tables/: the same content, with references written out as ADS links instead
of \\citet (the handbook has no bibliography), names for all targets that have one,
and an observing log with OB ids, re-executions and notes.

Usage:  python make_paper_tables.py [--out OVERLEAF_DIR] [--handbook HANDBOOK_DIR]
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


def star_name(alt_names, fallback=False):
    """Pick a Bayer (preferred) or Flamsteed designation and render it in LaTeX.

    With fallback=True, return the first other name (e.g. 'Herschel 36') if there is
    no Bayer or Flamsteed designation."""
    if not isinstance(alt_names, str):
        return ""
    names = [n.strip() for n in alt_names.split(";")]
    for n in names:                                    # Bayer: 'zet Per', 'del01 Ori'
        # optional component letter: 'tet01 Ori C'
        m = re.match(r"^([a-z]{2}[a-z.])(\d*)\s+([A-Z][a-z]{2})(\s+[A-Z])?$", n)
        if m and m.group(1) in GREEK:
            g = GREEK[m.group(1)]
            g = "o" if g == "omicron" else f"\\{g}"
            sup = f"^{{{int(m.group(2))}}}" if m.group(2) else ""
            comp = f"~{m.group(4).strip()}" if m.group(4) else ""
            return f"${g}{sup}$~{m.group(3)}{comp}"
    for n in names:                                    # Flamsteed: '13 Tau'
        if re.match(r"^\d+\s+[A-Z][a-z]{2}$", n):
            return n.replace(" ", "~")
    return tex(names[0]).replace(" ", "~") if fallback else ""


def tex(s):
    return str(s).replace("&", r"\&").replace("_", r"\_").replace("%", r"\%")


class RefNumbers:
    """Number references in order of first use; render the table-note list."""
    def __init__(self, refs, style="paper"):
        self.refs = refs.set_index("reference")
        self.order = []
        self.style = style          # "paper": \\citet{bibcode}; "handbook": ADS link
        self.rendered = []          # references rendered outside the numbered list

    def __call__(self, key):
        if key not in self.order:
            self.order.append(key)
        return str(self.order.index(key) + 1)

    def render(self, key):
        """One reference as LaTeX: \\citet (paper), ADS link (handbook) or plain text."""
        r = self.refs.loc[key]
        if key not in self.order and key not in self.rendered:
            self.rendered.append(key)            # remember for bibcodes()
        if isinstance(r["bibcode"], str) and r["bibcode"] and self.style == "handbook":
            url = ("https://ui.adsabs.harvard.edu/abs/"
                   + r["bibcode"].replace("&", "\\%26") + "/abstract")
            text = tex(r["short"]) if r["short"] else f"\\texttt{{{tex(r['bibcode'])}}}"
            return f"\\href{{{url}}}{{{text}}}"
        if isinstance(r["bibcode"], str) and r["bibcode"]:
            return f"\\citet{{{r['bibcode']}}}"
        return tex(r["short"])

    def note(self):
        return "; ".join(f"({i}) {self.render(k)}" for i, k in enumerate(self.order, 1)) + "."

    def bibcodes(self):
        return [self.refs.loc[k, "bibcode"] for k in self.order + self.rendered
                if isinstance(self.refs.loc[k, "bibcode"], str) and self.refs.loc[k, "bibcode"]]


def preferred(params, parameter):
    p = params[(params["parameter"] == parameter) & (params["preferred"] == 1)]
    return p.set_index("target")


def targets_table(targets, params, obs, refs, handbook=False):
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
            t.hd.replace(" ", "~"), star_name(t.alt_names, handbook), r,
            d.replace("-", "$-$", 1),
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
                     note="Coordinates and $V$ from SIMBAD. References: " + refs.note(),
                     size="scriptsize" if handbook else "small")


def fmt_value(row, digits):
    """Format a parameters.csv row for a decimal-aligned (r@{.}l) column pair.

    Returns (left, right): the part before the decimal point (with '<' or '>' for
    limits) and the part after it (decimals plus error), or None if there is no value.
    """
    if row is None:
        return None
    note = row["note"] if isinstance(row["note"], str) else ""
    if "unconstrained" in note.lower():
        return None
    whole, dec = f"{float(row['value']):.{digits}f}".split(".")
    if "upper limit" in note.lower():
        return "$<$" + whole, dec
    if "lower limit" in note.lower():
        return "$>$" + whole, dec
    errs = [float(e) for e in (row["err_lo"], row["err_hi"]) if pd.notna(e) and e != ""]
    if not errs:
        return whole, dec
    if len(errs) == 2 and abs(errs[0] - errs[1]) > 0.5 * 10 ** -digits:
        return whole, f"{dec}$^{{+{errs[1]:.{digits}f}}}_{{-{errs[0]:.{digits}f}}}$"
    return whole, f"{dec}$\\pm${max(errs):.{digits}f}"


# (parameter, header, decimals)
SIGHTLINE_COLS = [("EBV", r"$E(B-V)$", 2), ("RV", r"$R_V$", 2),
                  ("logNHI", r"$\log N(\mathrm{H\,I})$", 2),
                  ("logNH2", r"$\log N(\mathrm{H_2})$", 2),
                  ("fH2", r"$f(\mathrm{H_2})$", 2), ("Fstar", r"$F_*$", 2)]


def sightline_table(targets, params, refs, handbook=False):
    """One row per target. Each column header has a note naming its most common
    ("default") reference; values from any other reference carry a numbered mark."""
    pref = {par: preferred(params, par) for par, _, _ in SIGHTLINE_COLS}
    default = {par: pref[par]["reference"].value_counts().idxmax() for par, _, _ in SIGHTLINE_COLS}
    letters = "abcdefgh"
    lines = []
    for _, t in targets.iterrows():
        cells = [t.hd.replace(" ", "~")]
        for par, _, digits in SIGHTLINE_COLS:
            row = pref[par].loc[t.target] if t.target in pref[par].index else None
            if isinstance(row, pd.DataFrame):          # should not happen: one preferred row
                row = row.iloc[0]
            if par == "fH2" and row is not None and float(row["value"]) < 0.005:
                parts = ("$<$0", "01")      # tiny fractions, including those from N(H2) limits
            else:
                parts = fmt_value(row, digits)
            if parts is None:
                cells.append(r"\multicolumn{2}{c}{\ldots}")
                continue
            left, right = parts
            if row["reference"] != default[par]:
                sep = "\\," if right.endswith("}$") else ""   # clear of an asymmetric error
                right += f"{sep}$^{{({refs(row['reference'])})}}$"
            cells.append(f"{left} & {right}")
        lines.append(" & ".join(cells) + r" \\")
    head = "HD & " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{h}$^{{{letters[i]}}}$}}"
                                for i, (_, h, _) in enumerate(SIGHTLINE_COLS)) + r" \\"
    cols = "l" + "r@{.}l" * len(SIGHTLINE_COLS)     # decimal-aligned column pairs
    defaults = "; ".join(f"({letters[i]}) {h}: {refs.render(default[par])}"
                         for i, (par, h, _) in enumerate(SIGHTLINE_COLS))
    note = ("References: the column headers give the reference of most values in that "
            f"column: {defaults}. Values from other references are marked: {refs.note()}")
    return longtable(cols, head, lines,
                     caption="Line-of-sight properties of the EDIBLES targets: colour excess "
                             "$E(B-V)$, total-to-selective extinction $R_V$, H\\,{\\sc i} and "
                             "H$_2$ column densities (cm$^{-2}$), molecular fraction "
                             "$f(\\mathrm{H_2}) = 2N(\\mathrm{H_2})/[N(\\mathrm{H\\,I}) + "
                             "2N(\\mathrm{H_2})]$ and the depletion strength $F_*$.",
                     label="tab:sightlines", note=note,
                     size="scriptsize" if handbook else "small")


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


def observations_table_handbook(targets, obs):
    """Observing log for the handbook: adds OB id, re-executions and notes."""
    order = {t: i for i, t in enumerate(targets["target"])}
    hd = targets.set_index("target")["hd"]
    obs = obs.sort_values(["target", "tpl_start"], key=lambda s: s.map(order)
                          if s.name == "target" else s)
    notes, lines = [], []
    for _, o in obs.iterrows():
        text = o.note if isinstance(o.note, str) else ""
        # the automatic re-execution note is shown in its own column
        text = "; ".join(x for x in text.split("; ") if not x.startswith("OB executed on"))
        mark = ""
        if text:
            if text not in notes:
                notes.append(text)
            mark = f"({notes.index(text) + 1})"
        grade = o.eso_grade if isinstance(o.eso_grade, str) else ""
        lines.append(" & ".join([
            hd[o.target].replace(" ", "~"), o.tpl_start.replace("T", " "),
            re.search(r"\((\w)\)", o.prog_id).group(1), str(o.ob_id), o.settings,
            f"{o.n_exp_blue}/{o.n_exp_red}", str(o.ob_nights) if o.ob_nights > 1 else "",
            grade, o.in_dr5, mark]) + r" \\")
    head = (r"HD & Template start (UT) & Run & OB id & Setting & $N_\mathrm{exp}$ & "
            r"OB nights & Grade & In DR5 & Note \\")
    note = ("`OB nights': number of nights on which this OB was executed, if more than one; "
            "ESO repeats an OB only when an earlier execution failed or was outside the "
            "constraints. `Grade': ESO grade (requested from ESO, not yet available). "
            "$N_\\mathrm{exp}$: number of exposures in the blue/red arm. `partial': only one of "
            "the two arms is in DR5. ")
    note += " ".join(f"({i}) {tex(n)}." for i, n in enumerate(notes, 1))
    return longtable("llllllrlll", head, lines,
                     caption="Observing log of ESO programme 194.C-0833: every execution of an "
                             "observing template in the ESO archive.",
                     label="tab:obslog", note=note, size="scriptsize")


def longtable(cols, head, lines, caption, label, note, size="small"):

    return "\n".join([
        "% Generated by edibles/projects/dr5_paper/make_paper_tables.py -- do not edit by hand.",
        rf"\begin{{{size}}}",
        rf"\begin{{longtable}}{{{cols}}}",
        rf"\caption{{{caption}}}\label{{{label}}}\\",
        r"\hline\hline", head, r"\hline", r"\endfirsthead",
        rf"\caption{{continued.}}\\", r"\hline\hline", head, r"\hline", r"\endhead",
        r"\hline", r"\endfoot",
        r"\hline", r"\endlastfoot",
        *lines,
        r"\end{longtable}",
        rf"\end{{{size}}}",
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
    cited = list(dict.fromkeys(t_refs.bibcodes() + s_refs.bibcodes()))
    return files, cited


def build_handbook(targets, params, refs, obs):
    """Return {filename: tex} for the handbook appendix tables."""
    return {"targets.tex": targets_table(targets, params, obs,
                                         RefNumbers(refs, "handbook"), handbook=True),
            "sightlines.tex": sightline_table(targets, params,
                                              RefNumbers(refs, "handbook"), handbook=True),
            "observations.tex": observations_table_handbook(targets, obs)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=OVERLEAF, help="Overleaf project folder")
    ap.add_argument("--handbook", type=Path, help="also write the handbook tables here")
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

    if args.handbook:
        hbdir = args.handbook / "tables"
        hbdir.mkdir(exist_ok=True)
        for name, text in build_handbook(targets, params, refs, obs).items():
            (hbdir / name).write_text(text)
        print("wrote handbook tables in", hbdir)


if __name__ == "__main__":
    main()
