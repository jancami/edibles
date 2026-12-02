#!/usr/bin/env python
"""Query the ESO archive TAP service for all raw frames of EDIBLES (194.C-0833).

Writes, in this script's folder:
  eso_raw_all.csv         every raw frame (dbo.raw joined with ist.uves columns)
  eso_science_frames.csv  SCIENCE frames only, with derived `setting` and `arm`
  queries.adql            the exact ADQL queries used

Only the public programme ID is sent to the archive.
Run:  python query_eso.py
"""
import io
import os
import urllib.parse
import urllib.request

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TAP = "https://archive.eso.org/tap_obs/sync"
PROG = "194.C-0833%"

Q_RAW = f"""SELECT dp_id, prog_id, period, object, target, ra, dec, ra_pnt, dec_pnt,
  date_obs, exp_start, mjd_obs, exposure, dp_cat, dp_type, dp_tech, instrument, telescope,
  ins_mode, grat_path, filter_path, slit_path, ob_id, ob_name, obs_mode,
  tpl_id, tpl_name, tpl_start, tpl_seqno, tpl_expno, tpl_nexp, det_expid,
  tel_airm_start, tel_airm_end, tel_alt, tel_az,
  tel_ambi_fwhm_start, tel_ambi_fwhm_end, tel_ambi_rhum,
  release_date, last_mod_date, origfile, access_estsize
FROM dbo.raw
WHERE prog_id LIKE '{PROG}'
ORDER BY mjd_obs"""

Q_UVES = f"""SELECT dp_id, arm_name, grat_wlen, ins_mode AS uves_ins_mode, ob_targ_name, ob_start,
  ob_container_id, ob_container_type, slit_wid, slit_len, det_win1_binx, det_win1_biny,
  det_read_clock, exptime, dimm_fwhm_avg, dimm_fwhm_rms, moon_illu, night_flag, observing_mode
FROM ist.uves
WHERE prog_id LIKE '{PROG}'"""

Q_SUMMARY = f"""SELECT prog_id, dp_cat, COUNT(*) AS n, MIN(date_obs) AS first_date, MAX(date_obs) AS last_date
FROM dbo.raw
WHERE prog_id LIKE '{PROG}'
GROUP BY prog_id, dp_cat"""


def tap(query):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                   "MAXREC": "1000000", "QUERY": query}).encode()
    req = urllib.request.Request(TAP, data=data, headers={"User-Agent": "tap-client"})
    with urllib.request.urlopen(req, timeout=600) as r:
        txt = r.read().decode()
    return pd.read_csv(io.StringIO(txt))


def main():
    with open(os.path.join(HERE, "queries.adql"), "w") as f:
        for name, q in [("raw", Q_RAW), ("uves", Q_UVES), ("summary", Q_SUMMARY)]:
            f.write(f"-- {name}\n{q};\n\n")

    raw = tap(Q_RAW)
    uves = tap(Q_UVES)
    summ = tap(Q_SUMMARY)
    print("dbo.raw rows:", len(raw), " ist.uves rows:", len(uves))
    assert raw.dp_id.is_unique and uves.dp_id.is_unique
    df = raw.merge(uves, on="dp_id", how="left", validate="1:1")
    print("rows without ist.uves match:", df.arm_name.isna().sum())

    # setting: UVES grating central wavelength rounded to nm (346/437 blue, 564/860 red)
    df["setting"] = df["grat_wlen"].round().astype("Int64")
    df["arm"] = df["arm_name"]
    df.to_csv(os.path.join(HERE, "eso_raw_all.csv"), index=False)
    summ.to_csv(os.path.join(HERE, "eso_subrun_summary.csv"), index=False)

    sci = df[df.dp_cat == "SCIENCE"].copy()
    sci.to_csv(os.path.join(HERE, "eso_science_frames.csv"), index=False)
    print("science frames:", len(sci))
    print(sci.groupby(["arm", "setting"]).size())


if __name__ == "__main__":
    main()
