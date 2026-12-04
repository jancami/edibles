#!/usr/bin/env python
"""Group ESO science frames of 194.C-0833 into observations and cross-check
them against the DR5 combined files (read-only). Writes in this folder:
  eso_observations.csv  one row per template execution (ob_id, tpl_start)
  dr5_crosscheck.csv    one row per template execution x arm/setting, with DR5 match flags
  dr5_unmatched_files.csv  DR5 combined files with no ESO counterpart (may be empty)
  eso_summary.md
Run after query_eso.py:
  python crosscheck_dr5.py
"""
import os
import re

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
# folder with the DR5 combined files; override with the DR5_COMBINED environment variable
DR5 = os.environ.get("DR5_COMBINED",
                     os.path.expanduser("~/Dropbox/EDIBLES/DATA_RELEASES/DR5/combined"))

# Archive OBJECT names that are not HD numbers
ALIASES = {"KAPPAORI": "HD38771", "LAMBDASCO": "HD158926"}


def norm(name):
    n = re.sub(r"\s+", "", str(name)).upper()
    return ALIASES.get(n, n)


def night_of(ts):
    """Evening date of the Paranal night (UT - 12 h)."""
    return (pd.to_datetime(ts) - pd.Timedelta(hours=12)).dt.strftime("%Y-%m-%d")


def main():
    raw = pd.read_csv(os.path.join(HERE, "eso_raw_all.csv"))
    sci = pd.read_csv(os.path.join(HERE, "eso_science_frames.csv"))
    sci["target"] = sci["object"].map(norm)
    sci["night"] = night_of(sci["date_obs"])
    sci["tpl_start_s"] = sci["tpl_start"].str[:19]
    # the archive uses -1 for missing ASM seeing
    sci.loc[sci.tel_ambi_fwhm_start < 0, "tel_ambi_fwhm_start"] = float("nan")

    # --- DR5 files
    pat = re.compile(r"^(?P<target>.+?)_(?P<ts>\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d)_(?P<setting>\d{3})nm_(?P<arm>blue|redl|redu)\.fits$")
    rows, bad = [], []
    for f in sorted(os.listdir(DR5)):
        m = pat.match(f)
        if m:
            d = m.groupdict()
            d["file"] = f
            d["target"] = norm(d["target"])
            d["setting"] = int(d["setting"])
            rows.append(d)
        elif not f.startswith("."):
            bad.append(f)
    dr5 = pd.DataFrame(rows)
    dr5_keys = dr5.groupby(["target", "ts", "setting"])["arm"].apply(lambda a: ",".join(sorted(a))).to_dict()

    # --- per template x arm
    agg = dict(prog_id=("prog_id", "first"), ob_name=("ob_name", "first"), object=("object", "first"),
               night=("night", "first"), n_exposures=("dp_id", "size"), first_date_obs=("date_obs", "min"),
               last_date_obs=("date_obs", "max"), exptime_total=("exposure", "sum"),
               exptime_single=("exposure", "median"), tpl_nexp=("tpl_nexp", "first"),
               airmass=("tel_airm_start", "median"), asm_seeing=("tel_ambi_fwhm_start", "median"),
               dimm_seeing=("dimm_fwhm_avg", "median"), rhum=("tel_ambi_rhum", "median"),
               moon_illu=("moon_illu", "median"),
               twilight=("night_flag", lambda x: (x == "twilight").any()), slit_wid=("slit_wid", "first"))
    obs = (sci.groupby(["target", "ob_id", "tpl_start_s", "arm", "setting"]).agg(**agg).reset_index()
           .sort_values(["target", "tpl_start_s", "arm"]))
    obs = obs.rename(columns={"tpl_start_s": "tpl_start"})

    def dr5_arms(r):
        return dr5_keys.get((r.target, r.tpl_start, int(r.setting)), "")
    obs["dr5_arms"] = obs.apply(dr5_arms, axis=1)
    expected = {"BLUE": {"blue"}, "RED": {"redl", "redu"}}
    obs["in_dr5"] = obs.apply(lambda r: "yes" if expected[r.arm] <= set(r.dr5_arms.split(",")) else
                              ("partial" if r.dr5_arms else "no"), axis=1)
    # loose match: same target+setting+night present in DR5 under another timestamp
    dr5["night"] = night_of(dr5["ts"])
    dr5_nights = set(zip(dr5.target, dr5.setting, dr5.night))
    obs["dr5_same_night_other_ts"] = obs.apply(
        lambda r: r.in_dr5 != "yes" and (r.target, int(r.setting), r.night) in dr5_nights, axis=1)
    cols = ["target", "object", "prog_id", "night", "setting", "arm", "ob_id", "ob_name", "tpl_start",
            "n_exposures", "tpl_nexp", "first_date_obs", "last_date_obs", "exptime_single", "exptime_total",
            "airmass", "asm_seeing", "dimm_seeing", "rhum", "moon_illu", "twilight", "slit_wid",
            "in_dr5", "dr5_arms", "dr5_same_night_other_ts"]
    obs[cols].to_csv(os.path.join(HERE, "dr5_crosscheck.csv"), index=False)

    # --- per template (both arms)
    tpl = obs.groupby(["target", "ob_id", "tpl_start"]).agg(
        prog_id=("prog_id", "first"), night=("night", "first"),
        settings=("setting", lambda x: "+".join(str(v) for v in sorted(x))),
        n_exp_blue=("n_exposures", lambda x: int(x[obs.loc[x.index, "arm"] == "BLUE"].sum())),
        n_exp_red=("n_exposures", lambda x: int(x[obs.loc[x.index, "arm"] == "RED"].sum())),
        first_date_obs=("first_date_obs", "min"),
        in_dr5=("in_dr5", lambda x: "yes" if (x == "yes").all() else ("no" if (x == "no").all() else "partial")),
    ).reset_index().sort_values(["target", "tpl_start"])
    tpl.to_csv(os.path.join(HERE, "eso_observations.csv"), index=False)

    # --- DR5 files without ESO counterpart
    eso_keys = set(zip(obs.target, obs.tpl_start, obs.setting.astype(int)))
    dr5["has_eso"] = [(t, ts, s) in eso_keys for t, ts, s in zip(dr5.target, dr5.ts, dr5.setting)]
    unm = dr5[~dr5.has_eso]
    unm.to_csv(os.path.join(HERE, "dr5_unmatched_files.csv"), index=False)

    write_summary(raw, sci, obs, tpl, dr5, unm, bad)


def md_table(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        out.append("| " + " | ".join("" if pd.isna(v) else str(v) for v in r.values) + " |")
    return "\n".join(out)


def write_summary(raw, sci, obs, tpl, dr5, unm, bad):
    L = []
    A = L.append
    A("# EDIBLES (ESO 194.C-0833) archive inventory and DR5 cross-check\n")
    A(f"Generated by `query_eso.py` + `crosscheck_dr5.py` from the ESO TAP service "
      f"(https://archive.eso.org/tap_obs). Archive query date: "
      f"{pd.Timestamp.now().strftime('%Y-%m-%d')}. All frames are UVES at VLT UT2 "
      f"(instrument values: {', '.join(sorted(raw.instrument.unique()))}).\n")

    A("## 1. Sub-runs\n")
    pr = raw.groupby("prog_id").agg(n_all=("dp_id", "size"), first=("date_obs", "min"), last=("date_obs", "max"),
                                    periods=("period", lambda x: ",".join(str(v) for v in sorted(set(x)))))
    cat = raw.pivot_table(index="prog_id", columns="dp_cat", values="dp_id", aggfunc="size", fill_value=0)
    sr = sci.groupby("prog_id").agg(sci_first=("date_obs", "min"), sci_last=("date_obs", "max"),
                                    n_targets=("target", "nunique"))
    nt = tpl.groupby("prog_id").size().rename("n_obs (templates)")
    t = pr.join(cat).join(sr).join(nt).reset_index()
    for c in ["first", "last", "sci_first", "sci_last"]:
        t[c] = t[c].str[:10]
    tot = {"prog_id": "**total**", "n_all": len(raw)}
    for c in cat.columns:
        tot[c] = int(cat[c].sum())
    tot["n_targets"] = sci.target.nunique()
    tot["n_obs (templates)"] = len(tpl)
    t = pd.concat([t, pd.DataFrame([tot])], ignore_index=True)
    A(md_table(t) + "\n")
    A("`first`/`last` span all frame categories (CALIB frames attached to a run can be taken weeks after its "
      "last science frame); `sci_first`/`sci_last` are for SCIENCE frames only. Sub-runs A-H exist; no other "
      "suffix returns rows.\n")

    A("## 2. Calibration vs science frames\n")
    A(f"- {len(raw)} raw frames in total: " + ", ".join(f"{k} {v}" for k, v in raw.dp_cat.value_counts().items()) + ".")
    acq = raw[raw.dp_cat == "ACQUISITION"]
    A(f"- ACQUISITION frames ({len(acq)}, dp_type SLIT, dp_tech IMAGE) are UVES slit-viewer images. They carry the "
      "same ob_id/tpl_start, arm and setting as the science frames and come essentially one per science exposure "
      "(equal counts in 523 of 525 science templates, +1/+2 in the other two); the remaining "
      f"{int((acq.tpl_name == 'Dic2 Std Observation').sum())} belong to "
      "`Dic2 Std Observation` flux-standard templates.")
    A("- CALIB frames booked to the programme are lamp flats taken with the EDIBLES settings "
      "(LAMP,FLAT / LAMP,DFLAT / LAMP,TFLAT) plus 12 flux-standard (STD) frames. No BIAS or arc-lamp (LAMP,WAVE) "
      "frames carry the 194.C-0833 programme ID, so the full calibration set for reduction must come from the "
      "general UVES calibration plan (not inventoried here).")
    A(f"- Release dates of the raw frames range {raw.release_date.min()[:10]} to {raw.release_date.max()[:10]}; "
      "all are public now.\n")
    bt = raw.groupby(["dp_cat", "dp_type", "dp_tech"]).size().rename("n").reset_index()
    A(md_table(bt) + "\n")

    A("## 3. Science frames and settings\n")
    A(f"- {len(sci)} SCIENCE frames (dp_type OBJECT,POINT, dp_tech ECHELLE), templates `Dic1 Observation` "
      f"(DICHR#1: 346 + 564 nm) and `Dic2 Observation` (DICHR#2: 437 + 860 nm).")
    A("- Setting and arm come from `ist.uves`: `grat_wlen` (grating central wavelength, nm) and `arm_name` "
      "(BLUE/RED); `ins_mode` (DICHR#1/#2) in `dbo.raw` gives the dichroic. UVES writes a separate raw file per "
      "arm, so each red frame contains both red CCDs (redl + redu in DR5).\n")
    st = sci.groupby(["ins_mode", "arm", "setting"]).size().rename("n_frames").reset_index()
    A(md_table(st) + "\n")
    A(f"- Slit widths: " + ", ".join(f"{k}\" ({v} frames)" for k, v in sci.slit_wid.value_counts().items()) +
      "; binning 1x1 throughout.")
    A(f"- {int((sci.night_flag == 'twilight').sum())} science frames are flagged `twilight` by the archive "
      f"(`night_flag`), the rest `night`.")
    A("- The archive raw tables carry no OB quality grade or QC flag. Available condition columns are ASM seeing "
      "(`tel_ambi_fwhm_*`), DIMM seeing (`dimm_fwhm_avg`), airmass, humidity, moon illumination and `night_flag`; "
      "these are included in the CSVs. "
      f"ASM seeing is missing (archive value -1) for {int(sci.tel_ambi_fwhm_start.isna().sum())} science frames and "
      f"DIMM seeing for {int(sci.dimm_fwhm_avg.isna().sum())}; in `dr5_crosscheck.csv` the -1 values are treated as missing.\n")

    A("## 4. Targets\n")
    A(f"{sci.target.nunique()} distinct targets after normalising names ({sci.object.nunique()} distinct OBJECT "
      "strings). Normalisation: remove all whitespace and upper-case (e.g. 'HD  36695' -> HD36695; 'HD 116852' "
      "and 'HD116852' are the same star), and map `KAPPA ORI` -> HD38771, `LAMBDA SCO` -> HD158926. "
      "OBJECT, TARGET and ob_targ_name agree for all science frames.\n")
    dup = sci.groupby("target").object.unique()
    dup = dup[dup.map(len) > 1]
    if len(dup):
        A("Targets observed under more than one OBJECT spelling: " +
          "; ".join(f"{k} ({' / '.join(repr(x) for x in v)})" for k, v in dup.items()) + ".\n")
    if "HD94910" in set(sci.target):
        ag = sci[sci.target == "HD94910"]
        A(f"**AG Car (HD 94910) is in 194.C-0833**: {len(ag)} science frames, run(s) "
          f"{', '.join(sorted(ag.prog_id.unique()))}, OB name(s) {', '.join(sorted(ag.ob_name.unique()))}, "
          f"{ag.date_obs.min()[:10]} to {ag.date_obs.max()[:10]}.\n")

    pt = sci.pivot_table(index="target", columns="setting", values="dp_id", aggfunc="size", fill_value=0)
    pt.columns = [f"n_{c}" for c in pt.columns]
    tg = sci.groupby("target").agg(runs=("prog_id", lambda x: ",".join(sorted({p[-2] for p in x}))),
                                   n_nights=("night", "nunique"), n_obs=("tpl_start_s", "nunique"),
                                   first=("date_obs", "min"), last=("date_obs", "max"))
    tg["first"] = tg["first"].str[:10]
    tg["last"] = tg["last"].str[:10]
    tdr = tpl.groupby("target").in_dr5.apply(lambda x: f"{(x == 'yes').sum()}/{len(x)}").rename("obs_in_DR5")
    tt = pt.join(tg).join(tdr).reset_index()
    A("Per target: number of science frames per setting, number of distinct nights (evening date, UT-12h), "
      "number of observations (template executions), first/last date, and observations fully present in DR5.\n")
    A(md_table(tt) + "\n")

    A("## 5. Cross-check with DR5 `combined/`\n")
    A("**Matching.** An ESO *observation* is one execution of a UVES template, i.e. a unique (ob_id, tpl_start). "
      "Each template is one dichroic setting and produces a BLUE frame sequence (346 or 437) and a RED sequence "
      "(564 or 860). Inspection showed that the timestamp in DR5 file names equals TPL.START (to the second), "
      "not the DATE-OBS of the first exposure (which is 12-340 s later, median 74 s; the red arm starts ~4 s before blue). "
      "So the match key is (normalised target, tpl_start, setting); BLUE requires `<T>_<tpl_start>_<set>nm_blue.fits`, "
      "RED requires both `_redl` and `_redu`. This match is exact, with no tolerance needed. Target names in DR5 are "
      "already of the form HD######, and normalise to the same strings. As a secondary check "
      "`dr5_same_night_other_ts` flags unmatched rows where DR5 has the same target+setting in the same night under "
      "a different timestamp.\n")
    if bad:
        A(f"DR5 files not following the naming pattern (ignored): {', '.join(bad)}\n")
    n_arm = len(obs)
    A(f"- DR5 combined files parsed: {len(dr5)} ({dr5.target.nunique()} targets, "
      f"{dr5.groupby(['target', 'ts']).ngroups} distinct target+timestamp).")
    A(f"- ESO observations (templates): **{len(tpl)}**; fully in DR5: **{(tpl.in_dr5 == 'yes').sum()}**; "
      f"partially: {(tpl.in_dr5 == 'partial').sum()}; not in DR5: **{(tpl.in_dr5 == 'no').sum()}**.")
    A(f"- At arm/setting level: {n_arm} (template x arm) units; in DR5: {(obs.in_dr5 == 'yes').sum()}, partial "
      f"(only one of redl/redu): {(obs.in_dr5 == 'partial').sum()}, missing: {(obs.in_dr5 == 'no').sum()}.")
    A(f"- Rows not matched exactly but with a same-night DR5 file at another timestamp: "
      f"{int(obs.dr5_same_night_other_ts.sum())}.")
    A(f"- DR5 files with no ESO counterpart in 194.C-0833: **{len(unm)}**" +
      (": " + ", ".join(unm.file) if len(unm) else ".") + "\n")

    miss = obs[obs.in_dr5 != "yes"].copy()
    A("### ESO observations missing from DR5, grouped by target\n")
    if len(miss) == 0:
        A("None.\n")
    for tgt, g in miss.groupby("target"):
        ntot = (obs.target == tgt).sum()
        A(f"**{tgt}** ({g.object.iloc[0].strip()}): {len(g)} of {ntot} template x arm units missing")
        A("")
        A(md_table(g[["prog_id", "night", "setting", "arm", "ob_id", "ob_name", "tpl_start", "n_exposures",
                      "exptime_single", "airmass", "asm_seeing", "dimm_seeing", "twilight", "in_dr5",
                      "dr5_same_night_other_ts"]]) + "\n")

    A("## 6. Exact ADQL queries\n")
    A("Sent to `https://archive.eso.org/tap_obs/sync` with REQUEST=doQuery, LANG=ADQL, FORMAT=csv, MAXREC=1000000. "
      "The two frame queries are merged on dp_id (1:1, every dbo.raw row has an ist.uves row). "
      "Exploratory queries on TAP_SCHEMA.tables / TAP_SCHEMA.columns were used to find the columns.\n")
    with open(os.path.join(HERE, "queries.adql")) as f:
        A("```sql\n" + f.read().strip() + "\n```\n")

    A("## 7. Files\n")
    A("- `eso_raw_all.csv`: all raw frames (dbo.raw + ist.uves columns; `setting` = round(grat_wlen), `arm` = arm_name).")
    A("- `eso_science_frames.csv`: SCIENCE frames only.")
    A("- `eso_subrun_summary.csv`: counts per prog_id and dp_cat.")
    A("- `eso_observations.csv`: one row per template execution with DR5 status.")
    A("- `dr5_crosscheck.csv`: one row per template execution x arm (setting), with DR5 match columns.")
    A("- `dr5_unmatched_files.csv`: DR5 files with no ESO counterpart.")
    A("- `query_eso.py`, `crosscheck_dr5.py`, `queries.adql`: re-run in that order.")

    with open(os.path.join(HERE, "eso_summary.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L[:60]))


if __name__ == "__main__":
    main()
